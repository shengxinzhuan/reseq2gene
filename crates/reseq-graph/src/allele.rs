//! 等位基因（haplotig）识别与 purge。
//!
//! 二倍体样本中，杂合位点会让 compacted de Bruijn 图产生两条几乎等长的分支，
//! 两条等位 contig 都被保留（清理阶段不会像 tip 一样删除它们）。投影到参考
//! 坐标后，它们落在同一 locus、区间高度重合、序列一致性很高，且各自的 k-mer
//! 覆盖约为单倍型深度（λ/2）。本模块在每个 target region 内：
//!
//! 1. 用参考坐标区间重叠（默认短片段 80% 以上）+ 序列一致性（默认 ≥90%）建图；
//! 2. 连通分量即候选等位组，按长度/来源可靠性/锚点数选 primary；
//! 3. primary 与其余成员逐个复验（避免传递闭包把旁系同源混进来），通过的成员
//!    从 placements 中移除，记录到 `PurgeResult`，供单独输出；
//! 4. 对每个被 purge 的成员，逐个参考位点比较 primary/alt，输出候选杂合位点。
//!
//! 选择 primary（而不是做 consensus）保证了主输出是一条真实单倍型，不会在
//! 杂合位点产生嵌合序列；被移除的等位完整保留在 `target_purged.fa` 中。

use std::borrow::Cow;
use std::cmp::Ordering;

use rustc_hash::{FxHashMap, FxHashSet};

use rayon::prelude::*;
use crate::builder::revcomp_seq;
use crate::target::{PlacementSource, TargetPlacement};
use crate::types::Unitig;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PurgeClass {
    /// 两个 contig 是同一 locus 的不同等位（区间高度重合但不完全包含）。
    Allelic,
    /// 一个 contig 被另一个完全包含，属于重复/冗余片段。
    Contained,
}

impl PurgeClass {
    pub fn as_str(self) -> &'static str {
        match self {
            PurgeClass::Allelic => "allelic",
            PurgeClass::Contained => "contained",
        }
    }
}

#[derive(Debug, Clone)]
pub struct PurgedPlacement {
    pub region: usize,
    pub placement: TargetPlacement,
    /// 该组保留的 primary contig。
    pub primary_contig: usize,
    pub class: PurgeClass,
    /// 与 primary 在重叠区的一致性（仅统计双方都是 A/C/G/T 的位点）。
    pub identity: f64,
    /// 参与一致性计算的位点数。
    pub overlap_bp: usize,
    /// 让一致性最大的坐标偏移（alt 起点 + shift 对齐 primary）。
    pub shift: i64,
    /// primary/alt 在同一位点都非 N 且碱基不同的位点数。
    pub het_sites: usize,
}

#[derive(Debug, Clone)]
pub struct AlleleGroup {
    pub region: usize,
    pub primary_contig: usize,
    pub alt_contigs: Vec<usize>,
    /// 组内所有 alt 与 primary 的最低一致性。
    pub identity: f64,
    pub overlap_bp: usize,
    pub class: PurgeClass,
    pub het_sites: usize,
}

/// 一个候选杂合位点（primary 与 alt 在同一参考位置的非 N 碱基不同）。
#[derive(Debug, Clone, Copy)]
pub struct HetSite {
    pub region: usize,
    /// region 坐标系中的 0-based 位置。
    pub region_pos: i64,
    pub primary_contig: usize,
    pub alt_contig: usize,
    pub primary: u8,
    pub alt: u8,
    pub shift: i64,
}

#[derive(Debug, Clone, Default)]
pub struct PurgeStats {
    pub groups: usize,
    pub purged_placements: usize,
    pub purged_contigs: usize,
    pub purged_bp: u64,
    pub het_sites: usize,
    pub contained_placements: usize,
    /// gang 豁免：因两摆放主导成员不同而跳过的等位判定次数
    /// （建图 + primary 复验各计一次；仅 `--dup-groups` 激活时非零）。
    pub gang_exempt_pairs: usize,
    /// G6 熔断：命中 pair 预算、放弃等位判定的 region 数（宁留勿删，摆放全保）。
    pub aborted_regions: usize,
    /// 熔断 region 里被保留的摆放数（= 这些 region 未经等位清理）。
    pub aborted_placements: usize,
}

#[derive(Debug, Clone, Default)]
pub struct PurgeResult {
    pub purged: Vec<PurgedPlacement>,
    pub groups: Vec<AlleleGroup>,
    pub het: Vec<HetSite>,
    pub stats: PurgeStats,
}

#[derive(Debug, Clone, Copy)]
pub struct AlleleParams {
    pub enabled: bool,
    /// 判定等位所需的最低序列一致性。
    pub min_identity: f64,
    /// 重叠长度至少为较短 contig 的该比例。
    pub min_overlap: f64,
    /// 重叠的绝对长度下限（bp）；低覆盖组装里的几十 bp 碎片不足以判定等位。
    pub min_overlap_bp: usize,
    /// 重叠区 8-mer 多样性下限（distinct/possible）。卫星/低复杂度区低于该值。
    pub min_complexity: f64,
    /// 一致性比较时允许的坐标微调（bp），用于吸收蛋白/PE 放置的小偏移。
    pub max_shift: i64,
    /// 样本 k-mer 覆盖峰 λ（0 = 未知，跳过覆盖度门控）。
    pub coverage_peak: f64,
    /// 等位 contig 的覆盖度上限 = λ × 该比例。二倍体单条等位约为 λ/2，
    /// 取 0.7 既容忍共享侧翼造成的抬高，又排除全深度的旁系同源/重复拷贝。
    /// `polyploid ≥ 3`（`--ploidy`）时该上限乘 (P−0.5)、覆盖比上限乘
    /// max(3, P−0.5)：自多倍体的等位分支合法携带 1..P−1 份拷贝，二倍体先验
    /// 会把高剂量真等位当"全深度旁系"误删。0 = 二倍体语义（默认，字节不变）。
    pub max_cov_frac: f64,
    pub polyploid: usize,
    /// G6 熔断：单 region 允许扫描的 (i,j) 对预算（廉价拒绝也算数）。
    /// 串联阵列位点百万级摆放两两比对是单线程 O(n²) 黑洞（实测 80 万条一段
    /// 烧 4788 s）；超预算即放弃该 region 的等位判定、摆放全保（与 n<2 同
    /// 语义，宁留勿删）。**默认 0 = 不限（旧行为，逐字节）**：守卫批实测
    /// 合法串联段（2 段/13,823 摆放）可触 1e7 → 默认开启破坏产物基线，
    /// 转 opt-in（百万级阵列建议 1e7）。
    pub pair_budget: u64,
}

impl Default for AlleleParams {
    fn default() -> Self {
        AlleleParams {
            enabled: true,
            min_identity: 0.90,
            min_overlap: 0.80,
            min_overlap_bp: 60,
            min_complexity: 0.50,
            max_shift: 10,
            coverage_peak: 0.0,
            max_cov_frac: 0.70,
            polyploid: 0,
            pair_budget: 0,
        }
    }
}

/// 只有 DNA 唯一 k-mer 锚定的坐标是逐碱基精确的；蛋白/PE 放置存在
/// 密码子或间隙偏移，不能用来判定"同一位置的两个等位"。
fn exact_anchor(pl: &TargetPlacement) -> bool {
    matches!(pl.source, PlacementSource::Dna)
}

/// 摆放"归属"某成员的最低体覆盖比例；另要求优势交叠 ≥ 2× 次者（骑缝/
/// 塌缩 contig 对两个成员覆盖接近 → 二义 None，它确实同时代表两拷贝）。
/// 0.5 + 边距的组合让碎片化画布（大插入分歧把拷贝体打断）也不至于完全
/// 失去豁免能力，而完整骑缝 contig 仍被拒。
const DOM_FRAC: f64 = 0.50;

/// 摆放的优势 gang 成员（region 局部坐标）：取交叠唯一最大者，且须
/// ≥ `DOM_FRAC` × 该成员体长、≥ 2 × 次大交叠，否则 None（骑缝/无归属）。
/// 供 purge 豁免与 manifest 相位标注共用；只依赖交叠量与切片顺序无关。
pub fn dominant_member(slices: &[(i64, i64)], start: i64, len: usize) -> Option<usize> {
    let end = start + len as i64;
    let mut best: Option<(usize, i64, i64)> = None; // (idx, ov, body)
    let mut second = 0i64;
    for (i, &(lo, hi)) in slices.iter().enumerate() {
        let body = hi - lo;
        if body <= 0 {
            continue;
        }
        let ov = (end.min(hi) - start.max(lo)).max(0);
        match best {
            None => best = Some((i, ov, body)),
            Some((_, bo, _)) => {
                if ov > bo {
                    second = second.max(bo);
                    best = Some((i, ov, body));
                } else {
                    second = second.max(ov);
                }
            }
        }
    }
    let (bi, bo, body) = best?;
    if (bo as f64) < DOM_FRAC * body as f64 || bo < 2 * second {
        return None;
    }
    Some(bi)
}

/// 大 gang 成员片的区间查询加速器：按 lo 排序 + 前缀最大 hi，查询与
/// `dominant_member` 逐步等价（唯一最大覆盖/次大/阈值判定；并列正覆盖必
/// 返回 None）。大 region（成员片成百上千 × 百万级摆放）避免每摆放全扫。
struct SliceIndex {
    ranges: Vec<(i64, i64, usize)>,
    pref_max_hi: Vec<i64>,
}

impl SliceIndex {
    fn new(slices: &[(i64, i64)]) -> Self {
        let mut ranges: Vec<(i64, i64, usize)> = slices
            .iter()
            .enumerate()
            .filter(|(_, &(lo, hi))| hi > lo)
            .map(|(i, &(lo, hi))| (lo, hi, i))
            .collect();
        ranges.sort_unstable_by_key(|&(lo, hi, i)| (lo, hi, i));
        let mut pref_max_hi = Vec::with_capacity(ranges.len());
        let mut m = i64::MIN;
        for &(_, hi, _) in &ranges {
            m = m.max(hi);
            pref_max_hi.push(m);
        }
        SliceIndex {
            ranges,
            pref_max_hi,
        }
    }

    fn dominant_member(&self, start: i64, len: usize) -> Option<usize> {
        let end = start + len as i64;
        let r = self.ranges.partition_point(|&(lo, _, _)| lo < end);
        let mut best: Option<(usize, i64, i64)> = None; // (orig_idx, ov, body)
        let mut second = 0i64;
        for j in (0..r).rev() {
            if self.pref_max_hi[j] <= start {
                break;
            }
            let (lo, hi, orig) = self.ranges[j];
            if hi <= start {
                continue;
            }
            let ov = (end.min(hi) - start.max(lo)).max(0);
            let body = hi - lo;
            match best {
                None => best = Some((orig, ov, body)),
                Some((_, bo, _)) => {
                    if ov > bo {
                        second = second.max(bo);
                        best = Some((orig, ov, body));
                    } else {
                        second = second.max(ov);
                    }
                }
            }
        }
        let (bi, bo, body) = best?;
        if (bo as f64) < DOM_FRAC * body as f64 || bo < 2 * second {
            return None;
        }
        Some(bi)
    }
}

/// 等位对必须是"互为替代"的两条 contig，而不是一条长 contig 上的碎片：
/// 非包含关系时要求长度接近；同时覆盖度应处于同一量级（排除多拷贝重复）。
fn comparable_pair(
    contigs: &[Unitig],
    a: &TargetPlacement,
    b: &TargetPlacement,
    p: &AlleleParams,
) -> bool {
    if !exact_anchor(a) || !exact_anchor(b) {
        return false;
    }
    if a.len.min(b.len) < p.min_overlap_bp {
        return false;
    }
    let ca = contigs[a.contig].cov_mean;
    let cb = contigs[b.contig].cov_mean;
    // `--ploidy P`（polyploid ≥ 3）重参数化：等位分支合法携带 1..P−1 份拷贝
    // （深度 m·λ/2），二倍体先验上限 λ/2×1.4 会把高剂量真等位当"全深度旁系"
    // 误删；P 份全纯合属剂量 P、由 purged 快照全量可见，召回不误计。
    // polyploid = 0 时公式逐字节退回 `max_cov_frac` / 比值 3.0（默认路径不变）。
    let polyploid = p.polyploid.max(3);
    let cov_frac = if p.polyploid >= 3 {
        p.max_cov_frac * (polyploid as f64 - 0.5)
    } else {
        p.max_cov_frac
    };
    let ratio_lim = if p.polyploid >= 3 {
        (polyploid as f64 - 0.5).max(3.0)
    } else {
        3.0
    };
    if p.coverage_peak > 0.0 {
        let lim = p.coverage_peak * cov_frac;
        // 全深度 contig 是主干/旁系同源，不是单条等位。
        if ca > lim || cb > lim {
            return false;
        }
    }
    if ca > 0.0 && cb > 0.0 {
        let hi = ca.max(cb);
        let lo = ca.min(cb);
        if hi / lo > ratio_lim {
            return false;
        }
    }
    let (end_a, end_b) = (a.start + a.len as i64, b.start + b.len as i64);
    let tol = p.max_shift;
    let contained = (a.start >= b.start - tol && end_a <= end_b + tol)
        || (b.start >= a.start - tol && end_b <= end_a + tol);
    if !contained {
        let min_len = a.len.min(b.len) as f64;
        let max_len = a.len.max(b.len) as f64;
        if min_len / max_len < 0.80 {
            return false;
        }
    }
    true
}

#[inline]
fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// 取 contig 在自身坐标 i 处的碱基；flip 表示已相对参考反向。
#[inline]
fn base_at(u: &Unitig, flip: bool, i: i64) -> Option<u8> {
    if i < 0 || i as usize >= u.seq.len() {
        return None;
    }
    let b = if flip {
        comp(u.seq[u.seq.len() - 1 - i as usize])
    } else {
        u.seq[i as usize]
    };
    matches!(b, b'A' | b'C' | b'G' | b'T').then_some(b)
}

const fn acgt_table() -> [bool; 256] {
    let mut t = [false; 256];
    t[b'A' as usize] = true;
    t[b'C' as usize] = true;
    t[b'G' as usize] = true;
    t[b'T' as usize] = true;
    t
}
static ACGT_TABLE: [bool; 256] = acgt_table();

#[inline]
fn is_acgt(b: u8) -> bool {
    ACGT_TABLE[b as usize]
}

/// 8-mer code 的 reverse-complement（2-bit 分组反序 + 补码）。
#[inline]
fn rc8(code: u64) -> u64 {
    let x = (code as u16) ^ 0xFFFF;
    let x = ((x & 0x3333) << 2) | ((x & 0xCCCC) >> 2);
    let x = ((x & 0x0F0F) << 4) | ((x & 0xF0F0) >> 4);
    let x = ((x & 0x00FF) << 8) | ((x & 0xFF00) >> 8);
    x as u64
}

/// 8-mer 多样性：distinct canonical 8-mer / 可能的 8-mer 数。
/// 卫星重复（周期 ≤10）通常只有几个 distinct 8-mer，明显低于随机/编码序列；
/// 用 8-mer 而不是 4-mer，避免长随机序列被 4^4=256 的空间上限压低比例。
fn complexity(u: &Unitig, flip: bool, start: i64, end: i64) -> f64 {
    let mut seen: FxHashSet<u64> = FxHashSet::default();
    let mut total = 0usize;
    let mut code = 0u64;
    let mut n = 0u8;
    // 越界位置在旧实现里产生 None（reset code/n）；区间首/尾的越界不会影响
    // 有效区段内任何 8-mer，直接裁到序列有效范围可保持逐碱基等价。
    let len = u.seq.len() as i64;
    let lo = start.max(0);
    let hi = end.min(len);
    if hi <= lo {
        return 0.0;
    }
    let mut push = |b: u8| {
        if !is_acgt(b) {
            code = 0;
            n = 0;
            return;
        }
        let v = match b {
            b'A' => 0u64,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        };
        code = ((code << 2) | v) & 0xFFFF;
        // 只需要知道"已累积 ≥8 个碱基"；u8 不封顶会在长序列上溢出。
        if n < 8 {
            n += 1;
        }
        if n >= 8 {
            seen.insert(code.min(rc8(code)));
            total += 1;
        }
    };
    if flip {
        let seq = &u.seq;
        for i in lo..hi {
            push(comp(seq[len as usize - 1 - i as usize]));
        }
    } else {
        for &b in &u.seq[lo as usize..hi as usize] {
            push(b);
        }
    }
    if total == 0 {
        0.0
    } else {
        seen.len() as f64 / total as f64
    }
}

/// 对齐核心：在给定（已按 flip 定向的）序列切片上找最优 shift。
/// 与旧 `pair_identity` 的基读取语义逐位等价：越界/非 ACGT 碱基不计 valid，
/// 21 个 shift 按 identity（matches/valid）取优，identity 相同再比 valid/matches，
/// 完全并列保持先见 shift。`a_seq`/`b_seq` 是各自摆放坐标 0 起的定向序列。
#[allow(clippy::too_many_arguments)]
pub(crate) fn identity_on_seqs(
    a_seq: &[u8],
    pa_start: i64,
    pa_len: usize,
    b_seq: &[u8],
    pb_start: i64,
    pb_len: usize,
    min_overlap: f64,
    min_overlap_bp: usize,
    max_shift: i64,
) -> Option<(f64, usize, i64)> {
    let min_len = pa_len.min(pb_len) as i64;
    let need = ((min_len as f64 * min_overlap).ceil() as i64).max(min_overlap_bp as i64);
    if need <= 0 {
        return None;
    }
    let mut best: Option<(usize, usize, i64)> = None; // (matches, valid, shift)
    for d in -max_shift..=max_shift {
        let bstart = pb_start + d;
        let lo = pa_start.max(bstart);
        let hi = (pa_start + pa_len as i64).min(bstart + pb_len as i64);
        let ov = hi - lo;
        if ov < need {
            continue;
        }
        // 旧实现对越界索引 get→None：等价于把有效区间裁到双方真实序列长度。
        let end = hi
            .min(pa_start + a_seq.len() as i64)
            .min(bstart + b_seq.len() as i64);
        if end <= lo {
            continue;
        }
        let n = (end - lo) as usize;
        let ia0 = (lo - pa_start) as usize;
        let ib0 = (lo - bstart) as usize;
        let sa = &a_seq[ia0..ia0 + n];
        let sb = &b_seq[ib0..ib0 + n];
        let mut valid = 0usize;
        let mut matches = 0usize;
        for (&x, &y) in sa.iter().zip(sb.iter()) {
            let ok = is_acgt(x) & is_acgt(y);
            valid += ok as usize;
            matches += (ok & (x == y)) as usize;
        }
        if valid == 0 {
            continue;
        }
        let better = match best {
            None => true,
            Some((bm, bv, _)) => {
                // 先按 identity（matches/valid）比较，避免“匹配数更多但身份更低”的 shift 胜出；
                // identity 相同时再按 valid/matches 取更优，完全并列保持先见 shift。
                let lhs = (matches as u128) * (bv as u128);
                let rhs = (bm as u128) * (valid as u128);
                lhs > rhs || (lhs == rhs && (valid > bv || matches > bm))
            }
        };
        if better {
            best = Some((matches, valid, d));
        }
    }
    let (m, v, d) = best?;
    Some((m as f64 / v as f64, v, d))
}

/// 指定 shift（保持原 `identity_on_seqs` 的重叠/越界语义）下是否为
/// “所有有效碱基全匹配且有效碱基数 ≥ min_valid”。是则最佳 identity=1，
/// 且最佳有效位点数 ≥ min_valid——调用方可不依赖其余 shift 直接接受。
#[allow(clippy::too_many_arguments)]
pub(crate) fn perfect_match_at_shift(
    a_seq: &[u8],
    pa_start: i64,
    pa_len: usize,
    b_seq: &[u8],
    pb_start: i64,
    pb_len: usize,
    shift: i64,
    min_valid: usize,
) -> bool {
    let bstart = pb_start + shift;
    let lo = pa_start.max(bstart);
    let hi = (pa_start + pa_len as i64).min(bstart + pb_len as i64);
    let end = hi
        .min(pa_start + a_seq.len() as i64)
        .min(bstart + b_seq.len() as i64);
    if end <= lo {
        return false;
    }
    let n = (end - lo) as usize;
    let ia0 = (lo - pa_start) as usize;
    let ib0 = (lo - bstart) as usize;
    let sa = &a_seq[ia0..ia0 + n];
    let sb = &b_seq[ib0..ib0 + n];
    let mut valid = 0usize;
    for (&x, &y) in sa.iter().zip(sb.iter()) {
        if is_acgt(x) & is_acgt(y) {
            if x != y {
                return false;
            }
            valid += 1;
        }
    }
    valid >= min_valid
}

/// 在允许的坐标偏移内，找使身份最高的对齐；返回 (identity, 比较位点数, shift)。
/// `pub(crate)`：等位判定（purge）与倍性分簇（ploidy）共用同一对齐语义。
#[allow(clippy::too_many_arguments)]
pub(crate) fn pair_identity(
    a: &Unitig,
    pa: &TargetPlacement,
    b: &Unitig,
    pb: &TargetPlacement,
    min_overlap: f64,
    min_overlap_bp: usize,
    min_complexity: f64,
    max_shift: i64,
) -> Option<(f64, usize, i64)> {
    let min_len = pa.len.min(pb.len) as i64;
    let need = ((min_len as f64 * min_overlap).ceil() as i64).max(min_overlap_bp as i64);
    if need <= 0 {
        return None;
    }
    // flip 后的序列只构造一次，避免内层每个碱基重复 reverse-index/complement。
    let a_seq: Cow<'_, [u8]> = if pa.flip {
        Cow::Owned(revcomp_seq(&a.seq))
    } else {
        Cow::Borrowed(&a.seq[..])
    };
    let b_seq: Cow<'_, [u8]> = if pb.flip {
        Cow::Owned(revcomp_seq(&b.seq))
    } else {
        Cow::Borrowed(&b.seq[..])
    };
    let (ident, valid, d) = identity_on_seqs(
        &a_seq,
        pa.start,
        pa.len,
        &b_seq,
        pb.start,
        pb.len,
        min_overlap,
        min_overlap_bp,
        max_shift,
    )?;
    // 低复杂度重叠（卫星/串联重复）不参与等位判定：这里的"一致性"没有意义。
    // min_complexity ≤ 0 时复杂度门恒不拒绝（旧实现仍白算两次 HashSet）。
    if min_complexity > 0.0 {
        let bstart = pb.start + d;
        let lo = pa.start.max(bstart);
        let hi = (pa.start + pa.len as i64).min(bstart + pb.len as i64);
        let ca = complexity(a, pa.flip, lo - pa.start, hi - pa.start);
        let cb = complexity(b, pb.flip, lo - bstart, hi - bstart);
        if ca.min(cb) < min_complexity {
            return None;
        }
    }
    Some((ident, valid, d))
}

/// 等位连通性用的快速门：语义等价于
/// `pair_identity(..).is_some_and(|(ident, _, _)| ident >= min_identity)`，
/// 但（a）逐 shift 扫描时用保守上界提前终止不可能达阈值的 shift；
/// （b）只对通过 min_identity 的最佳 shift 计算复杂度门（identity 不过时
/// 原实现的复杂度结果必被调用方丢弃）；（c）shift 顺序与比较规则保持不变
/// （并列时取先见 shift，复杂度门使用的 shift 与原实现一致）。
#[allow(clippy::too_many_arguments)]
pub(crate) fn pair_passes_allele_gate(
    a: &Unitig,
    pa: &TargetPlacement,
    b: &Unitig,
    pb: &TargetPlacement,
    min_overlap: f64,
    min_overlap_bp: usize,
    min_complexity: f64,
    max_shift: i64,
    min_identity: f64,
) -> bool {
    let min_len = pa.len.min(pb.len) as i64;
    let need = ((min_len as f64 * min_overlap).ceil() as i64).max(min_overlap_bp as i64);
    if need <= 0 {
        return false;
    }
    let a_seq: Cow<'_, [u8]> = if pa.flip {
        Cow::Owned(revcomp_seq(&a.seq))
    } else {
        Cow::Borrowed(&a.seq[..])
    };
    let b_seq: Cow<'_, [u8]> = if pb.flip {
        Cow::Owned(revcomp_seq(&b.seq))
    } else {
        Cow::Borrowed(&b.seq[..])
    };
    let mut best: Option<(usize, usize, i64)> = None;
    for d in -max_shift..=max_shift {
        let bstart = pb.start + d;
        let lo = pa.start.max(bstart);
        let hi = (pa.start + pa.len as i64).min(bstart + pb.len as i64);
        let ov = hi - lo;
        if ov < need {
            continue;
        }
        let end = hi
            .min(pa.start + a_seq.len() as i64)
            .min(bstart + b_seq.len() as i64);
        if end <= lo {
            continue;
        }
        let n = (end - lo) as usize;
        let ia0 = (lo - pa.start) as usize;
        let ib0 = (lo - bstart) as usize;
        let sa = &a_seq[ia0..ia0 + n];
        let sb = &b_seq[ib0..ib0 + n];
        let mut valid = 0usize;
        let mut matches = 0usize;
        let mut cut = false;
        for (k, (&x, &y)) in sa.iter().zip(sb.iter()).enumerate() {
            let ok = is_acgt(x) & is_acgt(y);
            valid += ok as usize;
            matches += (ok & (x == y)) as usize;
            // 保守上界：当前前缀 (matches+remaining)/(valid+remaining) 是最终
            // identity 的上界（剩余全为匹配），低于阈值即可安全放弃该 shift。
            if (k & 31) == 31 {
                let r = n - k - 1;
                let ub = (matches + r) as f64 / (valid + r).max(1) as f64;
                if ub < min_identity - 1e-9 {
                    cut = true;
                    break;
                }
            }
        }
        if cut || valid == 0 {
            continue;
        }
        if (matches as f64 / valid as f64) < min_identity {
            continue;
        }
        let better = match best {
            None => true,
            Some((bm, bv, _)) => {
                let lhs = (matches as u128) * (bv as u128);
                let rhs = (bm as u128) * (valid as u128);
                lhs > rhs || (lhs == rhs && (valid > bv || matches > bm))
            }
        };
        if better {
            best = Some((matches, valid, d));
        }
    }
    let Some((_, _, d)) = best else {
        return false;
    };
    if min_complexity > 0.0 {
        let bstart = pb.start + d;
        let lo = pa.start.max(bstart);
        let hi = (pa.start + pa.len as i64).min(bstart + pb.len as i64);
        let ca = complexity(a, pa.flip, lo - pa.start, hi - pa.start);
        let cb = complexity(b, pb.flip, lo - bstart, hi - bstart);
        if ca.min(cb) < min_complexity {
            return false;
        }
    }
    true
}

/// 收集 primary 与 alt 在同一坐标上的差异位点（使用 pair_identity 选出的 shift）。
fn collect_het(
    a: &Unitig,
    pa: &TargetPlacement,
    b: &Unitig,
    pb: &TargetPlacement,
    shift: i64,
    region: usize,
    out: &mut Vec<HetSite>,
) -> usize {
    let bstart = pb.start + shift;
    let lo = pa.start.max(bstart);
    let hi = (pa.start + pa.len as i64).min(bstart + pb.len as i64);
    let mut n = 0usize;
    for p in lo..hi {
        if let (Some(x), Some(y)) = (
            base_at(a, pa.flip, p - pa.start),
            base_at(b, pb.flip, p - bstart),
        ) {
            if x != y {
                out.push(HetSite {
                    region,
                    region_pos: p,
                    primary_contig: pa.contig,
                    alt_contig: pb.contig,
                    primary: x,
                    alt: y,
                    shift,
                });
                n += 1;
            }
        }
    }
    n
}

fn source_rank(s: PlacementSource) -> u8 {
    match s {
        PlacementSource::Dna => 0,
        PlacementSource::Protein => 1,
        PlacementSource::Spliced => 2,
        PlacementSource::Pe => 3,
        PlacementSource::PeNovel => 4,
        PlacementSource::Orf => 5,
        PlacementSource::PanRescue => 6,
    }
}

fn find(uf: &mut [usize], mut x: usize) -> usize {
    while uf[x] != x {
        let p = uf[uf[x]];
        uf[x] = p;
        x = p;
    }
    x
}

/// 一批候选对（按收集序）并行判可比/豁免/等位门，再按原序并查集 union；
/// 返回跨成员豁免计数。并查集 union 顺序与逐对串行完全一致 → 连通分量与
/// 根编号逐字节等价。
#[allow(clippy::too_many_arguments)]
fn eval_pair_batch(
    contigs: &[Unitig],
    slot: &[TargetPlacement],
    p: &AlleleParams,
    doms: &[Option<usize>],
    pairs: &[(u32, u32)],
    uf: &mut [usize],
) -> usize {
    type PairEval = (usize, Vec<(u32, u32)>);
    let evals: Vec<PairEval> = pairs
        .par_chunks(4096)
        .map(|chunk| {
            let mut ex = 0usize;
            let mut es: Vec<(u32, u32)> = Vec::new();
            for &(iu, ju) in chunk {
                let i = iu as usize;
                let j = ju as usize;
                let (a, pa) = (&contigs[slot[i].contig], &slot[i]);
                let (b, pb) = (&contigs[slot[j].contig], &slot[j]);
                if !comparable_pair(contigs, pa, pb, p) {
                    continue;
                }
                if matches!(
                    (doms.get(i), doms.get(j)),
                    (Some(Some(x)), Some(Some(y))) if x != y
                ) {
                    ex += 1;
                    continue;
                }
                if pair_passes_allele_gate(
                    a,
                    pa,
                    b,
                    pb,
                    p.min_overlap,
                    p.min_overlap_bp,
                    p.min_complexity,
                    p.max_shift,
                    p.min_identity,
                ) {
                    es.push((iu, ju));
                }
            }
            (ex, es)
        })
        .collect();
    let mut exempt = 0usize;
    for (ex, es) in evals {
        exempt += ex;
        for (iu, ju) in es {
            let i = iu as usize;
            let j = ju as usize;
            let ra = find(uf, i);
            let rb = find(uf, j);
            if ra != rb {
                uf[ra] = rb;
            }
        }
    }
    exempt
}

/// 在每个 region 内识别等位组，移除 alt placements 并返回被清理的等位信息。
///
/// `placements` 会被原地过滤：只保留每个 locus 的 primary 及无法判定为等位的
/// contig。参考坐标与序列本身没有被修改。
///
/// `gang_slices`：`--dup-groups` 激活时传入的每 region gang 成员片段
/// （region 局部坐标，长度必须与 `placements` 一致；无 gang 的 region 给空
/// Vec）。两个摆放各自主导**不同**成员时跳过等位判定：在合并域里这更可能
/// 是相邻拷贝而非同一位点的两条等位，purge 会把真实拷贝当 alt 丢掉。
///
/// `expect_copies`：`--pan-graph-assist` 供给的每 region 跨画布期望拷贝数
/// （pan loci 成员数，长度必须与 `placements` 一致）。值 N ≥2 的 region 把
/// 等位覆盖上限按 N 份拷贝平摊（`max_cov_frac ÷ N`，复用 comparable_pair
/// 同一处覆盖门）：半/低深度下的串联拷贝对不再被二倍体先验误判为等位而
/// 合并（paralog 宁留勿删，只收紧不放松）。N≤1 或未提供时逐字节等于现行为
/// （默认路径 `None` 完全不变）。
pub fn purge_alleles(
    contigs: &[Unitig],
    placements: &mut [Vec<TargetPlacement>],
    p: &AlleleParams,
    gang_slices: Option<&[Vec<(i64, i64)>]>,
    expect_copies: Option<&[u32]>,
) -> PurgeResult {
    let mut res = PurgeResult::default();
    if !p.enabled || p.min_identity <= 0.0 || p.min_overlap <= 0.0 {
        return res;
    }

    // 外层按 region 并行（重叠两两比对 + 逐对一致性复验是真正的 CPU 开销）；
    // 保序 collect 保证 purged/groups/het 的 region 顺序与串行逐字节一致。
    let per_region: Vec<(
        Option<Vec<TargetPlacement>>,
        Vec<PurgedPlacement>,
        Vec<AlleleGroup>,
        Vec<HetSite>,
        usize,
        usize,
    )> = placements
        .par_iter_mut()
        .enumerate()
        .map(|(ri, slot)| {
            let mut purged: Vec<PurgedPlacement> = Vec::new();
            let mut groups: Vec<AlleleGroup> = Vec::new();
            let mut het_out: Vec<HetSite> = Vec::new();
            let mut exempt = 0usize;
            let n = slot.len();
            if n < 2 {
                return (None, purged, groups, het_out, exempt, 0);
            }
            // P1 剂量门（--pan-graph-assist expect_copies，paralog 宁留勿删）：
            // 跨画布期望 N 份拷贝的 region，单份拷贝的覆盖上限按 N 份平摊
            // （cov_frac ÷ max(1, N)），复用 comparable_pair 同一处覆盖门：
            // 半/低深度下会被二倍体先验误判为等位的拷贝对不再合并。N≤1 或
            // None 时 rp 与 p 按位相同 → 默认路径逐字节不变。
            let copies = expect_copies.map_or(1usize, |ec| (ec[ri] as usize).max(1));
            let rp = if copies > 1 {
                AlleleParams {
                    max_cov_frac: p.max_cov_frac / copies as f64,
                    ..*p
                }
            } else {
                *p
            };
            let p = &rp;
            // 预计算每个摆放的优势成员（gang region 才有意义）。
            let slices: &[(i64, i64)] = gang_slices.map_or(&[][..], |g| &g[ri]);
            // 短于 min_overlap_bp 的摆放在 pair 扫描的 comparable_pair 即被拒，
            // 永不会走到 cross_member → 其 dom 无消费者（None 即可）；大成员
            // 片用区间索引查询，避免 1.6M 摆放 × 数千成员片的全扫描。
            let doms: Vec<Option<usize>> = if slices.is_empty() {
                Vec::new()
            } else if slices.len() > 8 {
                let idx = SliceIndex::new(slices);
                slot.iter()
                    .map(|pl| {
                        if pl.len < p.min_overlap_bp {
                            None
                        } else {
                            idx.dominant_member(pl.start, pl.len)
                        }
                    })
                    .collect()
            } else {
                slot.iter()
                    .map(|pl| {
                        if pl.len < p.min_overlap_bp {
                            None
                        } else {
                            dominant_member(slices, pl.start, pl.len)
                        }
                    })
                    .collect()
            };
            let cross_member = |i: usize, j: usize| -> bool {
                matches!((doms.get(i), doms.get(j)), (Some(Some(x)), Some(Some(y))) if x != y)
            };

        // ---- 1. 以"近同区间 + 高一致性"建并查集 ----
        let mut uf: Vec<usize> = (0..n).collect();
        // purge 只清理 DNA 精确锚定；非 DNA placement 不参与 pair 扫描，
        // 避免大量 protein/PE/spliced 行把 active撑大并触发 pair_budget 熔断。
        let mut order: Vec<usize> = (0..n).filter(|&i| exact_anchor(&slot[i])).collect();
        order.sort_unstable_by_key(|&i| slot[i].start);
        // G6 熔断：本 region 可扫描的 pair 数（retain 扫 + 内层扫都算，以
        // retain 前的 active 长为保守上界）。order 与 active 均确定性演化，
        // 断点可复现；0 = 不限（旧行为）。
        let mut work_left = p.pair_budget;
        let mut aborted = false;
        let mut done_parallel = false;

            // 超大 region（如 pan 合并出的 48Mb 域，1.6M 摆放）外层 region 并行度
            // 只剩 1 线程：pair 关系是纯函数，先把候选对按原顺序收集（廉价重叠
            // 过滤），再并行判 comparable/identity，最后按原顺序并查集 union。
            // union 序列与原串行逐对一致 → 连通分量/根/primary/输出逐字节不变。
            // 仅 pair_budget==0 走此路（预算熔断依赖确定性扫描计数，保持串行）。
            const PAR_MIN_N: usize = 100_000;
            const PAR_BATCH: usize = 1_000_000;
            if p.pair_budget == 0 && n >= PAR_MIN_N {
                // 流式分批：超过一批即并行评估并按原序 union，再继续收集——内存
                // 有上界且不再因 >20M 候选对回退单线程；union 序列与全量收集一致。
                let mut pairs: Vec<(u32, u32)> = Vec::with_capacity(1 << 20);
                let mut active: Vec<usize> = Vec::new();
                for &i in &order {
                    let (si, ei) = {
                        let pl = &slot[i];
                        (pl.start, pl.start + pl.len as i64)
                    };
                    active.retain(|&j| {
                        let pj = &slot[j];
                        pj.start + pj.len as i64 > si
                    });
                    for &j in &active {
                        let (sj, ej) = {
                            let pj = &slot[j];
                            (pj.start, pj.start + pj.len as i64)
                        };
                        if sj > ei + p.max_shift {
                            break;
                        }
                        // comparable_pair 先拒短 contig；提前做可避免无谓存对。
                        if slot[i].len < p.min_overlap_bp || slot[j].len < p.min_overlap_bp {
                            continue;
                        }
                        let ov = (ei.min(ej) - si.max(sj)).max(0);
                        let min_len = slot[i].len.min(slot[j].len) as i64;
                        let need = ((min_len as f64 * p.min_overlap).ceil() as i64)
                            .max(p.min_overlap_bp as i64);
                        if ov + 2 * p.max_shift < need {
                            continue;
                        }
                        // 已同分量且非跨成员：block 之前的批次已合并，后续无需再
                        // 送入 pair 评估（union 序与豁免计数不变）。
                        if find(&mut uf, i) == find(&mut uf, j) && !cross_member(i, j) {
                            continue;
                        }
                        pairs.push((i as u32, j as u32));
                        if pairs.len() >= PAR_BATCH {
                            exempt += eval_pair_batch(contigs, slot, p, &doms, &pairs, &mut uf);
                            pairs.clear();
                        }
                    }
                    active.push(i);
                }
                if !pairs.is_empty() {
                    exempt += eval_pair_batch(contigs, slot, p, &doms, &pairs, &mut uf);
                }
                done_parallel = true;
            }

            if !done_parallel {
                let mut active: Vec<usize> = Vec::new();
                for &i in &order {
                    let (si, ei) = {
                        let pl = &slot[i];
                        (pl.start, pl.start + pl.len as i64)
                    };
                    if p.pair_budget > 0 {
                        let cost = 2 * active.len() as u64 + 1;
                        if work_left < cost {
                            aborted = true;
                            break;
                        }
                        work_left -= cost;
                    }
                    active.retain(|&j| {
                        let pj = &slot[j];
                        pj.start + pj.len as i64 > si
                    });
                    for &j in &active {
                        let (sj, ej) = {
                            let pj = &slot[j];
                            (pj.start, pj.start + pj.len as i64)
                        };
                        // active 按 start 升序；start 已超过 ei+max_shift 时，
                        // 即使允许最大 shift 也不可能再有足够重叠，可直接 break。
                        if sj > ei + p.max_shift {
                            break;
                        }
                        let ov = (ei.min(ej) - si.max(sj)).max(0);
                        let min_len = slot[i].len.min(slot[j].len) as i64;
                        let need = ((min_len as f64 * p.min_overlap).ceil() as i64)
                            .max(p.min_overlap_bp as i64);
                        // shift 最多会改变 2*max_shift 的重叠量，先做廉价拒绝
                        if ov + 2 * p.max_shift < need {
                            continue;
                        }
                        // 传递闭包已在同一分量且非跨成员：comparable_pair / pair_identity
                        // 都不改变连通性与豁免计数，提前跳过（逐字节等价；巨型重复
                        // 阵列里多数 pair 在同分量后不再做无谓覆盖/比对）。
                        let same_comp = find(&mut uf, i) == find(&mut uf, j);
                        if same_comp && !cross_member(i, j) {
                            continue;
                        }
                        let (a, pa) = (&contigs[slot[i].contig], &slot[i]);
                        let (b, pb) = (&contigs[slot[j].contig], &slot[j]);
                        if !comparable_pair(contigs, pa, pb, p) {
                            continue;
                        }
                        if cross_member(i, j) {
                            // 各自归属同组不同拷贝：宁留两条真拷贝，不做等位删除。
                            exempt += 1;
                            continue;
                        }
                        if same_comp {
                            continue;
                        }
                        if pair_passes_allele_gate(
                            a,
                            pa,
                            b,
                            pb,
                            p.min_overlap,
                            p.min_overlap_bp,
                            p.min_complexity,
                            p.max_shift,
                            p.min_identity,
                        ) {
                            let ra = find(&mut uf, i);
                            let rb = find(&mut uf, j);
                            if ra != rb {
                                uf[ra] = rb;
                            }
                        }
                    }
                    active.push(i);
                }
            }
            if aborted {
                // 熔断：该 region 放弃等位判定。摆放原样保留（kept=None 即不动），
                // 半途 union 与豁免计数一并作废——要么整段可信，要么整段弃用。
                return (None, Vec::new(), Vec::new(), Vec::new(), 0, n);
            }


        // ---- 2. 连通分量 → 选 primary，逐成员复验后清理 ----
        let mut comps: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
        for i in 0..n {
            let r = find(&mut uf, i);
            comps.entry(r).or_default().push(i);
        }
        let mut roots: Vec<usize> = comps.keys().copied().collect();
        roots.sort_unstable();

        let mut drop: FxHashSet<usize> = FxHashSet::default();

        for root in roots {
            let mut members = comps.remove(&root).unwrap_or_default();
            if members.len() < 2 {
                continue;
            }
            // primary：优先覆盖更长，其次来源可靠、锚点多、覆盖度高。
            members.sort_by(|&x, &y| {
                let a = &slot[x];
                let b = &slot[y];
                b.len
                    .cmp(&a.len)
                    .then_with(|| source_rank(a.source).cmp(&source_rank(b.source)))
                    .then_with(|| b.anchors.cmp(&a.anchors))
                    .then_with(|| {
                        contigs[b.contig]
                            .cov_mean
                            .partial_cmp(&contigs[a.contig].cov_mean)
                            .unwrap_or(Ordering::Equal)
                    })
                    .then_with(|| a.contig.cmp(&b.contig))
            });

            let pi = members[0];
            let pp = slot[pi].clone();
            let (pa_u, pa_pl) = (&contigs[pp.contig], &pp);
            let mut alt_contigs: Vec<usize> = Vec::new();
            let mut group_ident = 1.0f64;
            let mut group_overlap = 0usize;
            let mut group_het = 0usize;
            let mut group_class = PurgeClass::Contained;

            for &mi in &members[1..] {
                let pm = slot[mi].clone();
                if !comparable_pair(contigs, pa_pl, &pm, p) {
                    continue;
                }
                if cross_member(pi, mi) {
                    // 传递闭包把不同拷贝带进来了：复验同样豁免，成员保住。
                    exempt += 1;
                    continue;
                }
                // 直接对 primary 复验：传递闭包可能把旁系同源/低一致性片段带进来。
                let Some((ident, valid, shift)) = pair_identity(
                    pa_u,
                    pa_pl,
                    &contigs[pm.contig],
                    &pm,
                    p.min_overlap,
                    p.min_overlap_bp,
                    p.min_complexity,
                    p.max_shift,
                ) else {
                    continue;
                };
                if ident < p.min_identity {
                    continue;
                }

                let tol = p.max_shift;
                let contained = pm.len < pp.len
                    && pm.start >= pp.start - tol
                    && pm.start + pm.len as i64 <= pp.start + pp.len as i64 + tol;
                let class = if contained {
                    PurgeClass::Contained
                } else {
                    PurgeClass::Allelic
                };
                if class == PurgeClass::Allelic {
                    group_class = PurgeClass::Allelic;
                }

                let mut het_rows = Vec::new();
                let het = collect_het(
                    pa_u,
                    pa_pl,
                    &contigs[pm.contig],
                    &pm,
                    shift,
                    ri,
                    &mut het_rows,
                );
                het_out.extend(het_rows);
                group_het += het;
                group_ident = group_ident.min(ident);
                group_overlap += valid;

                purged.push(PurgedPlacement {
                    region: ri,
                    placement: pm.clone(),
                    primary_contig: pp.contig,
                    class,
                    identity: ident,
                    overlap_bp: valid,
                    shift,
                    het_sites: het,
                });
                alt_contigs.push(pm.contig);
                drop.insert(mi);
            }

            if alt_contigs.is_empty() {
                continue;
            }
            groups.push(AlleleGroup {
                region: ri,
                primary_contig: pp.contig,
                alt_contigs,
                identity: group_ident,
                overlap_bp: group_overlap,
                class: group_class,
                het_sites: group_het,
            });
        }

        let kept = if !drop.is_empty() {
            let mut kept = Vec::with_capacity(n.saturating_sub(drop.len()));
            for (i, pl) in slot.iter().enumerate() {
                if !drop.contains(&i) {
                    kept.push(pl.clone());
                }
            }
            Some(kept)
        } else {
            None
        };
        (kept, purged, groups, het_out, exempt, 0)
        })
        .collect();
    for (ri, (kept, pv, gv, hv, ex, ab)) in per_region.into_iter().enumerate() {
        if let Some(k) = kept {
            placements[ri] = k;
        }
        res.purged.extend(pv);
        res.groups.extend(gv);
        res.het.extend(hv);
        res.stats.gang_exempt_pairs += ex;
        if ab > 0 {
            res.stats.aborted_regions += 1;
            res.stats.aborted_placements += ab;
        }
    }

    // ---- 3. 汇总 ----
    let unique: FxHashSet<usize> = res.purged.iter().map(|x| x.placement.contig).collect();
    res.stats.groups = res.groups.len();
    res.stats.purged_placements = res.purged.len();
    res.stats.purged_contigs = unique.len();
    res.stats.purged_bp = unique.iter().map(|&c| contigs[c].seq.len() as u64).sum();
    res.stats.het_sites = res.het.len();
    res.stats.contained_placements = res
        .purged
        .iter()
        .filter(|x| x.class == PurgeClass::Contained)
        .count();
    res
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x >> 33
        }
    }

    fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = lcg(seed);
        (0..n).map(|_| b"ACGT"[rng() as usize % 4]).collect()
    }

    fn unitig(seq: Vec<u8>) -> Unitig {
        Unitig {
            n_kmers: seq.len().saturating_sub(24),
            seq,
            cov_min: 5,
            cov_mean: 7.5,
            cov_max: 12,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    fn dna(contig: usize, start: i64, len: usize) -> TargetPlacement {
        TargetPlacement { qstart: 0,
            contig,
            start,
            len,
            flip: false,
            anchors: 100,
            source: PlacementSource::Dna,
        }
    }

    fn spliced(contig: usize, start: i64, len: usize) -> TargetPlacement {
        TargetPlacement { qstart: 0,
            contig,
            start,
            len,
            flip: false,
            anchors: 100,
            source: PlacementSource::Spliced,
        }
    }

    const OTHER: [u8; 4] = [b'C', b'G', b'T', b'A'];

    fn mutate(seq: &mut [u8], pos: usize) {
        seq[pos] = OTHER[b"ACGT".iter().position(|&b| b == seq[pos]).unwrap()];
    }

    #[test]
    fn polyploid_pair_coverage_gate_scales_with_ploidy() {
        // comparable_pair 的二倍体覆盖门随 --ploidy 重参数化：
        // 自四倍体的 3.5:1 等位剂量对（3 份塌缩 vs 1 份）合法。
        let a = rand_seq(1500, 31);
        let mut b = a.clone();
        mutate(&mut b, 700);
        mutate(&mut b, 900);
        let mut ca = unitig(a);
        let mut cb = unitig(b);
        ca.cov_mean = 7.0;
        cb.cov_mean = 2.0;
        let contigs = vec![ca, cb];
        let mut params = AlleleParams {
            coverage_peak: 4.0,
            max_cov_frac: 0.7,
            polyploid: 4,
            ..AlleleParams::default()
        };
        let pair_ok = comparable_pair(
            &contigs,
            &dna(0, 250, 1500),
            &dna(1, 250, 1500),
            &params,
        );
        assert!(pair_ok, "3.5:1 剂量对应被 polyploid=4 门接受");
        // 同覆盖对回到二倍体语义：比值 3.5 > 3 被拒（默认行为不变）。
        params.polyploid = 0;
        assert!(!comparable_pair(
            &contigs,
            &dna(0, 250, 1500),
            &dna(1, 250, 1500),
            &params,
        ));
    }

    #[test]
    fn complexity_matches_naive_with_flip_and_ambiguous_bases() {
        fn naive(u: &Unitig, flip: bool, start: i64, end: i64) -> f64 {
            let mut seen: FxHashSet<u64> = FxHashSet::default();
            let mut total = 0usize;
            let mut code = 0u64;
            let mut n = 0u8;
            for i in start..end {
                let Some(b) = base_at(u, flip, i) else {
                    code = 0;
                    n = 0;
                    continue;
                };
                let v = match b {
                    b'A' => 0u64,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                code = ((code << 2) | v) & 0xFFFF;
                if n < 8 {
                    n += 1;
                }
                if n >= 8 {
                    let mut x = code;
                    let mut rc = 0u64;
                    for _ in 0..8 {
                        rc = (rc << 2) | ((x & 3) ^ 3);
                        x >>= 2;
                    }
                    seen.insert(code.min(rc));
                    total += 1;
                }
            }
            if total == 0 {
                0.0
            } else {
                seen.len() as f64 / total as f64
            }
        }
        let mut seq = rand_seq(180, 77);
        seq[20] = b'N';
        seq[55] = b'X';
        seq[120] = b'n';
        let u = unitig(seq);
        for flip in [false, true] {
            for (s, e) in [(-5, 200), (0, 180), (15, 140), (30, 30), (100, 60)] {
                let got = complexity(&u, flip, s, e);
                let want = naive(&u, flip, s, e);
                assert!((got - want).abs() < 1e-12, "{flip} {s}..{e}: {got} != {want}");
            }
        }
    }

    #[test]
    fn pair_passes_allele_gate_matches_pair_identity_threshold() {
        let mut seed = 99u64;
        let mut rng = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) as usize
        };
        let bases = b"ACGT";
        for case in 0..300 {
            let len = 30 + (rng() % 120);
            let a: Vec<u8> = (0..len).map(|_| bases[rng() % 4]).collect();
            let mut b = a.clone();
            // 随机替换 0..25% 碱基，部分 case 加 N / 长度差异
            let rate = rng() % 26;
            for x in b.iter_mut() {
                if rng() % 100 < rate {
                    *x = bases[rng() % 4];
                }
            }
            if case % 11 == 0 && len > 10 {
                b.insert(5, b'N');
            }
            let start_a = (rng() % 10) as i64;
            let start_b = (rng() % 10) as i64;
            let contigs = [unitig(a.clone()), unitig(b.clone())];
            let pa = TargetPlacement {
                qstart: 0,
                contig: 0,
                start: start_a,
                len: a.len(),
                flip: case % 2 == 0,
                anchors: 5,
                source: PlacementSource::Dna,
            };
            let pb = TargetPlacement {
                qstart: 0,
                contig: 1,
                start: start_b,
                len: b.len(),
                flip: case % 3 == 0,
                anchors: 5,
                source: PlacementSource::Dna,
            };
            let min_identity = 0.80 + (rng() % 15) as f64 / 100.0;
            let min_complexity = if case % 4 == 0 { 0.0 } else { 0.5 };
            let max_shift = (rng() % 5) as i64;
            let got = pair_passes_allele_gate(
                &contigs[0],
                &pa,
                &contigs[1],
                &pb,
                0.5,
                10,
                min_complexity,
                max_shift,
                min_identity,
            );
            let want = pair_identity(
                &contigs[0],
                &pa,
                &contigs[1],
                &pb,
                0.5,
                10,
                min_complexity,
                max_shift,
            )
            .is_some_and(|(ident, _, _)| ident >= min_identity);
            assert_eq!(
                got, want,
                "case={case} len={len} min_id={min_identity} mc={min_complexity}"
            );
        }
    }

    #[test]
    fn pair_identity_prefers_higher_identity_shift() {
        // d=0：3/5 匹配（identity 0.6）；d=1：3/3 匹配（identity 1.0）。
        // 旧实现按 matches 单独比较会保留 d=0，修复后应选 d=1。
        let contigs = vec![unitig(b"AAAAA".to_vec()), unitig(b"AAATT".to_vec())];
        let pa = dna(0, 0, 5);
        let pb = dna(1, 0, 5);
        let (ident, valid, shift) =
            pair_identity(&contigs[0], &pa, &contigs[1], &pb, 0.5, 1, 0.0, 1).unwrap();
        assert_eq!(shift, 1);
        assert_eq!(valid, 4);
        assert!((ident - 0.75).abs() < 1e-9);
    }

    #[test]
    fn purges_allelic_pair_and_reports_het() {
        let a = rand_seq(1500, 7);
        let mut b = a.clone();
        mutate(&mut b, 700);
        mutate(&mut b, 900);
        let contigs = vec![unitig(a), unitig(b)];
        let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];

        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert_eq!(res.purged.len(), 1, "{:?}", res.stats);
        assert_eq!(res.groups.len(), 1);
        assert_eq!(res.het.len(), 2);
        assert!(res.purged[0].identity > 0.99);
        assert_eq!(res.purged[0].class, PurgeClass::Allelic);
        assert_eq!(pls[0].len(), 1, "alt placement must be removed");
        assert_eq!(pls[0][0].contig, 0, "longer/first contig should be primary");
    }

    #[test]
    fn purge_pair_scan_ignores_non_dna_placements() {
        let a = rand_seq(1500, 17);
        let mut b = a.clone();
        mutate(&mut b, 700);
        mutate(&mut b, 900);
        let contigs = vec![unitig(a), unitig(b)];
        let mut pls = vec![vec![
            dna(0, 250, 1500),
            dna(1, 250, 1500),
            // 非 DNA 噪声放在 DNA 之前，旧实现会把 active 撑大并触发 pair_budget 熔断。
            spliced(0, 0, 1500),
            spliced(0, 10, 1500),
            spliced(0, 20, 1500),
            spliced(0, 30, 1500),
            spliced(0, 40, 1500),
        ]];
        let params = AlleleParams {
            pair_budget: 5,
            ..AlleleParams::default()
        };
        let res = purge_alleles(&contigs, &mut pls, &params, None, None);
        assert_eq!(res.stats.aborted_regions, 0, "{:?}", res.stats);
        assert_eq!(res.purged.len(), 1, "{:?}", res.stats);
    }

    #[test]
    fn contained_fragment_is_purged_as_redundant() {
        let a = rand_seq(1500, 11);
        let b = a[400..1000].to_vec();
        let contigs = vec![unitig(a), unitig(b)];
        let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 650, 600)]];

        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert_eq!(res.purged.len(), 1);
        assert_eq!(res.purged[0].class, PurgeClass::Contained);
        assert_eq!(res.purged[0].het_sites, 0);
        assert_eq!(pls[0].len(), 1);
    }

    // ---- G6 purge 熔断 ----

    #[test]
    fn pair_budget_unlimited_matches_large_budget_byte_identical() {
        // 预算 0（默认/opt-in 关）与未触顶大预算：结果逐字节一致（预算只在触顶段起作用）。
        let a = rand_seq(1500, 7);
        let mut contigs = Vec::new();
        let mut region = Vec::new();
        for k in 0..4usize {
            let mut s = a.clone();
            mutate(&mut s, 300 + 60 * k);
            mutate(&mut s, 1200 + 37 * k);
            contigs.push(unitig(s));
            region.push(dna(k, 250, 1500));
        }
        let run = |budget: u64| {
            let mut pls = vec![region.clone()];
            let res = purge_alleles(
                &contigs,
                &mut pls,
                &AlleleParams {
                    pair_budget: budget,
                    ..AlleleParams::default()
                },
                None,
                None,
            );
            (
                format!("{:?}", res.purged),
                format!("{:?}", res.groups),
                format!("{:?}", res.het),
                format!("{:?}", pls[0]),
            )
        };
        let legacy = run(0);
        let within = run(10_000_000);
        assert_eq!(legacy.0, within.0);
        assert_eq!(legacy.1, within.1);
        assert_eq!(legacy.2, within.2);
        assert_eq!(legacy.3, within.3);
    }

    #[test]
    fn tiny_pair_budget_aborts_region_and_keeps_all_placements() {
        // 该 pair 在不限预算下会删 1 条；预算=1 时整段熔断：摆放全保、只计数。
        let a = rand_seq(1500, 7);
        let mut b = a.clone();
        mutate(&mut b, 700);
        mutate(&mut b, 900);
        let contigs = vec![unitig(a), unitig(b)];
        let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];
        let res = purge_alleles(
            &contigs,
            &mut pls,
            &AlleleParams {
                pair_budget: 1,
                ..AlleleParams::default()
            },
            None,
            None,
        );
        assert!(res.purged.is_empty() && res.groups.is_empty() && res.het.is_empty());
        assert_eq!(res.stats.aborted_regions, 1);
        assert_eq!(res.stats.aborted_placements, 2);
        assert_eq!(pls[0].len(), 2, "熔断语义 = 宁留勿删");
    }

    #[test]
    fn pair_budget_abort_is_region_local_and_deterministic() {
        // region0 正常（4 pair 预算内），region1 百万级拷贝（触顶熔断）；
        // 同输入重跑逐字节一致。
        let a = rand_seq(1500, 21);
        let mut b = a.clone();
        mutate(&mut b, 700);
        mutate(&mut b, 900);
        let mut contigs = vec![unitig(a.clone()), unitig(b)];
        for _ in 0..200 {
            contigs.push(unitig(a.clone()));
        }
        let mk = || -> Vec<Vec<TargetPlacement>> {
            let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];
            pls.push((2..202).map(|c| dna(c, 250, 1500)).collect());
            pls
        };
        let run = || {
            let mut pls = mk();
            let res = purge_alleles(
                &contigs,
                &mut pls,
                &AlleleParams {
                    pair_budget: 1000,
                    ..AlleleParams::default()
                },
                None,
                None,
            );
            (
                format!("{:?}", res.purged),
                format!("{:?}", res.stats),
                pls.iter().map(|v| v.len()).collect::<Vec<_>>(),
            )
        };
        let (dbg1, st1, keep1) = run();
        let (dbg2, st2, keep2) = run();
        assert_eq!(dbg1, dbg2, "熔断断点必须可复现");
        assert_eq!(st1, st2);
        assert_eq!(keep1, keep2);
        assert_eq!(dbg1.matches("region: 0").count(), 1, "region0 应正常 purge");
        assert_eq!(keep1, vec![1, 200], "region0 删冗、region1 熔断全保");
        assert!(st1.contains("aborted_regions: 1") && st1.contains("aborted_placements: 200"));
    }

    #[test]
    fn chained_component_survives_same_set_skip() {
        // a∪b、a∪c 建图后 (b,c) 已在同一分量——同集跳过不得改变分量/复验结果。
        let a = rand_seq(1500, 7);
        let mut m1 = a.clone();
        mutate(&mut m1, 300);
        mutate(&mut m1, 320);
        let mut m2 = a.clone();
        mutate(&mut m2, 700);
        mutate(&mut m2, 900);
        let contigs = vec![unitig(a), unitig(m1), unitig(m2)];
        let mut pls = vec![vec![
            dna(0, 250, 1500),
            dna(1, 250, 1500),
            dna(2, 250, 1500),
        ]];
        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert_eq!(res.groups.len(), 1, "三条近同拷贝须归一个分量");
        assert_eq!(res.purged.len(), 2);
        assert_eq!(res.het.len(), 4, "primary 对两 alt 各复验出 2 个位点");
        assert_eq!(pls[0].len(), 1);
    }

    /// Regression: outer region loop was parallelized — high region indices
    /// must index the correct region (caught a from_mut shadowing panic).
    #[test]
    fn many_regions_purge_with_high_indices() {
        let a = rand_seq(1500, 21);
        let b = a[400..1000].to_vec();
        let contigs = vec![unitig(a), unitig(b)];
        // 5000 个 region：前 1000 有等位冗余对（应 purge），其余单条
        let mut pls: Vec<Vec<TargetPlacement>> = (0..5000u32)
            .map(|ri| {
                if ri < 1000 {
                    vec![dna(0, 250, 1500), dna(1, 650, 600)]
                } else {
                    vec![dna(0, 250, 1500)]
                }
            })
            .collect();
        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert_eq!(res.purged.len(), 1000, "region 顺序不得错位");
        assert!(res.purged.iter().map(|p| p.region).eq(0..1000), "purged 按 region 升序");
        assert!(res.groups.iter().map(|g| g.region).eq(0..1000));
        for ri in 0..1000 {
            assert_eq!(pls[ri].len(), 1, "region {ri} 应删冗余");
            assert_eq!(pls[ri][0].contig, 0);
        }
        for ri in 1000..5000 {
            assert_eq!(pls[ri].len(), 1, "region {ri} 不应被误动");
        }
    }

    #[test]
    fn divergent_overlap_is_not_purged() {
        let a = rand_seq(1500, 13);
        let mut b = a.clone();
        // 20% divergence，应低于默认 0.90，不形成等位组
        for i in (0..1500).step_by(5) {
            mutate(&mut b, i);
        }
        let contigs = vec![unitig(a), unitig(b)];
        let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];

        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert!(res.purged.is_empty(), "divergent paralog must be kept");
        assert_eq!(pls[0].len(), 2);
    }

    #[test]
    fn flip_is_handled() {
        let a = rand_seq(1200, 17);
        let b: Vec<u8> = a.iter().rev().map(|&x| comp(x)).collect();
        let contigs = vec![unitig(a), unitig(b)];
        let mut flipped = dna(1, 300, 1200);
        flipped.flip = true;
        let mut pls = vec![vec![dna(0, 300, 1200), flipped]];

        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert_eq!(res.purged.len(), 1);
        assert!(res.purged[0].identity > 0.999);
        assert_eq!(res.het.len(), 0);
    }

    #[test]
    fn coverage_gate_separates_alleles_from_full_depth_repeats() {
        let a = rand_seq(1500, 31);
        let mut b = a.clone();
        mutate(&mut b, 700);

        // 两个等位都在 λ/2 附近（λ=15）→ 成对
        let mut ca = unitig(a.clone());
        ca.cov_mean = 7.0;
        let mut cb = unitig(b.clone());
        cb.cov_mean = 8.0;
        let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];
        let p = AlleleParams {
            coverage_peak: 15.0,
            ..AlleleParams::default()
        };
        let res = purge_alleles(&[ca, cb], &mut pls, &p, None, None);
        assert_eq!(res.groups.len(), 1, "{:?}", res.stats);

        // 同序列但覆盖度 ≈λ：纯合/重复，不应被当作等位
        let mut ca = unitig(a);
        ca.cov_mean = 15.0;
        let mut cb = unitig(b);
        cb.cov_mean = 14.0;
        let mut pls = vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];
        let res = purge_alleles(&[ca, cb], &mut pls, &p, None, None);
        assert!(res.groups.is_empty(), "{:?}", res.stats);
        assert_eq!(pls[0].len(), 2, "full-depth pair must be kept");
    }

    /// 参考串上真实串联重复形态：两个成员体重叠 2500bp，两拷贝 contig
    /// 从同一参考串剪出（重叠区序列一致 → 高"一致性"，正是被误判等位的形态）。
    fn tandem_master() -> Vec<u8> {
        rand_seq(8600, 41)
    }

    /// 同组不同拷贝的近同 contig 对：gang 片段给定时必须豁免，否则被当等位删。
    #[test]
    fn gang_slices_exempt_cross_member_pairs() {
        let s = tandem_master();
        let mut c1 = s[3500..8500].to_vec();
        for pos in [100usize, 1200, 2400] {
            mutate(&mut c1, pos); // 与拷贝 A 的重叠区只差 3 bp（99.9% 一致）
        }
        let contigs = vec![unitig(s[1000..6000].to_vec()), unitig(c1)];
        let slices = vec![vec![(1000, 6000), (3500, 8500)]];
        let p = AlleleParams {
            min_overlap: 0.4,
            ..AlleleParams::default()
        };
        let mut pls = vec![vec![dna(0, 1000, 5000), dna(1, 3500, 5000)]];
        let res = purge_alleles(&contigs, &mut pls, &p, Some(&slices), None);
        assert_eq!(res.purged.len(), 0, "distinct copies must survive");
        assert_eq!(res.stats.gang_exempt_pairs, 1);
        assert_eq!(pls[0].len(), 2);
        assert!(res.het.is_empty(), "豁免的拷贝间差异不得混进 het.tsv");

        // 对照：同数据不给 slices → 照常 purge（默认路径行为不变）。
        let mut pls2 = vec![vec![dna(0, 1000, 5000), dna(1, 3500, 5000)]];
        let res2 = purge_alleles(&contigs, &mut pls2, &p, None, None);
        assert_eq!(res2.purged.len(), 1);
        assert_eq!(res2.purged[0].class, PurgeClass::Allelic);
    }

    #[test]
    fn dominant_member_requires_single_body_covering_candidate() {
        let s = [(1000, 6000), (3500, 8500)]; // 两个 5000bp 体，重叠 2500
        assert_eq!(dominant_member(&s, 1000, 5000), Some(0));
        assert_eq!(dominant_member(&s, 3500, 5000), Some(1));
        assert_eq!(dominant_member(&s, 2250, 5000), None, "两体各覆盖 3750：二义");
        assert_eq!(dominant_member(&s, 4000, 1000), None, "深处重叠区：各 1000 不够格");
        assert_eq!(dominant_member(&s, 5000, 1500), None, "两体都 <75%：无归属");
        // flank 外溢（真实拷贝 contig 的常态）不影响归属判定：体覆盖 100%
        assert_eq!(dominant_member(&s, 700, 6550), None, "骑缝 + 外溢：仍二义");
        assert_eq!(dominant_member(&[(2000, 4000)], 1900, 2200), Some(0));
    }

    /// 跨成员对经"骑缝"第三条 contig 传递成组：建图豁免 + primary 复验豁免
    /// 各触发一次；骑缝 contig 自身仍按普通等位被 purge（它确实冗余）。
    #[test]
    fn gang_exempt_survives_transitive_group() {
        let s = tandem_master();
        let mut c2 = s[2250..7250].to_vec(); // 骑缝：两体各覆盖 3750 → 无主导
        mutate(&mut c2, 1400);
        mutate(&mut c2, 1600); // 与拷贝 A 在重叠区差 2 bp
        let contigs = vec![
            unitig(s[1000..6000].to_vec()),
            unitig(s[3500..8500].to_vec()),
            unitig(c2),
        ];
        let slices = vec![vec![(1000, 6000), (3500, 8500)]];
        let p = AlleleParams {
            min_overlap: 0.4,
            ..AlleleParams::default()
        };
        let mut pls = vec![vec![
            dna(0, 1000, 5000),
            dna(1, 3500, 5000),
            dna(2, 2250, 5000),
        ]];
        let res = purge_alleles(&contigs, &mut pls, &p, Some(&slices), None);
        assert_eq!(res.stats.gang_exempt_pairs, 2, "建图 1 + 复验 1");
        assert_eq!(res.purged.len(), 1, "只剩骑缝 contig 被 purge");
        assert_eq!(res.purged[0].placement.contig, 2);
        assert_eq!(pls[0].len(), 2, "两条拷贝 contig 都保住");
        assert_eq!(res.het.len(), 2, "骑缝 vs primary 的真等位位点照常上报");
    }

    #[test]
    fn slice_index_matches_dominant_member_when_large() {
        let mut x = 0x1357_9bdf_2468_ace0u64;
        let mut rnd = |m: i64| -> i64 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (((x >> 33) as i64) % m).abs()
        };
        for trial in 0..20 {
            let n = 9 + trial * 3;
            let mut slices: Vec<(i64, i64)> = Vec::new();
            let mut cur = 0i64;
            for _ in 0..n {
                let lo = cur + rnd(5000);
                let body = 1 + rnd(5000);
                let hi = lo + body;
                slices.push((lo, hi));
                cur = lo + rnd(3000);
            }
            // 混入空/反身体与重叠片
            slices.push((1000, 1000));
            slices.push((8000, 7000));
            slices.push((slices[0].0 + 100, slices[0].1 + 500));
            let idx = SliceIndex::new(&slices);
            for _ in 0..2000 {
                let start = rnd(40_000) - 1000;
                let len = 1 + rnd(3000) as usize;
                assert_eq!(
                    idx.dominant_member(start, len),
                    dominant_member(&slices, start, len),
                    "trial={trial} start={start} len={len} slices={slices:?}"
                );
            }
        }
    }

    #[test]
    fn large_region_parallel_pair_path_matches_serial_result() {
        // n≥100k 触发大 region 并行 pair 路径：50k 个互不重叠位置各一对相同
        // 等位（80bp≥min_overlap_bp=60）；每个分量应恰保留 1 条 primary、
        // 清理 1 条 alt，与串行语义一致。
        let seq = rand_seq(80, 71);
        let contigs = vec![unitig(seq)];
        let mut region: Vec<TargetPlacement> = Vec::with_capacity(100_000);
        for k in 0..50_000i64 {
            region.push(dna(0, k * 1000, 80));
            region.push(dna(0, k * 1000, 80));
        }
        let mut pls = vec![region];
        let res = purge_alleles(&contigs, &mut pls, &AlleleParams::default(), None, None);
        assert_eq!(res.groups.len(), 50_000);
        assert_eq!(res.purged.len(), 50_000);
        assert_eq!(pls[0].len(), 50_000);
        assert_eq!(res.het.len(), 0);
    }

    #[test]
    fn disabled_keeps_everything() {
        let a = rand_seq(800, 19);
        let b = a.clone();
        let contigs = vec![unitig(a), unitig(b)];
        let mut pls = vec![vec![dna(0, 0, 800), dna(1, 0, 800)]];
        let p = AlleleParams {
            enabled: false,
            ..AlleleParams::default()
        };
        let res = purge_alleles(&contigs, &mut pls, &p, None, None);
        assert!(res.purged.is_empty());
        assert_eq!(pls[0].len(), 2);
    }

    /// `--pan-graph-assist` P1 剂量门（paralog 宁留勿删）：expect_copies=N 的
    /// region 覆盖上限 ÷N（每份拷贝剂量平摊）：二倍体门（lim=0.7λ=10.5）会
    /// 把 7/8 深度的一对近同拷贝当等位合并，expect=2 时（lim=5.25）互不吞。
    /// expect≤1 与 None 逐字节等于关闭态；只作用于声明 region。
    #[test]
    fn expect_copies_tightens_dosage_ceiling_per_region() {
        let a = rand_seq(1500, 31);
        let mut b = a.clone();
        mutate(&mut b, 700);
        let mut ca = unitig(a);
        ca.cov_mean = 7.0;
        let mut cb = unitig(b);
        cb.cov_mean = 8.0;
        let p = AlleleParams {
            coverage_peak: 15.0,
            ..AlleleParams::default()
        };
        let mk = || vec![vec![dna(0, 250, 1500), dna(1, 250, 1500)]];

        // 基线：二倍体门（lim=10.5）下 7/8 低于上限 → 判等位组并合并
        let mut pls_off = mk();
        let off = purge_alleles(&[ca.clone(), cb.clone()], &mut pls_off, &p, None, None);
        assert_eq!(off.groups.len(), 1, "{:?}", off.stats);
        assert_eq!(pls_off[0].len(), 1);

        // expect=1 → 与基线一致
        let mut pls_1 = mk();
        let one = purge_alleles(
            &[ca.clone(), cb.clone()],
            &mut pls_1,
            &p,
            None,
            Some(&[1u32]),
        );
        assert_eq!(one.groups.len(), 1, "{:?}", one.stats);
        assert_eq!(pls_1[0].len(), 1);

        // expect=2 → 上限 ÷2 = 5.25 < 7/8 → 不再合并（两拷贝互不吞，摆放全保）
        let mut pls_2 = mk();
        let two = purge_alleles(
            &[ca.clone(), cb.clone()],
            &mut pls_2,
            &p,
            None,
            Some(&[2u32]),
        );
        assert!(two.groups.is_empty(), "{:?}", two.stats);
        assert_eq!(pls_2[0].len(), 2);

        // 两个 region：只声明 region 0 期望 2 份 → 仅 region 0 不合并
        let mut pls = vec![
            vec![dna(0, 250, 1500), dna(1, 250, 1500)],
            vec![dna(0, 250, 1500), dna(1, 250, 1500)],
        ];
        let mix = purge_alleles(&[ca, cb], &mut pls, &p, None, Some(&[2u32, 1u32][..]));
        assert_eq!(mix.groups.len(), 1, "{:?}", mix.stats);
        assert_eq!(mix.purged[0].region, 1);
        assert_eq!(pls[0].len(), 2, "期望 2 份的 region 不合并");
        assert_eq!(pls[1].len(), 1, "expect=1 的 region 照旧合并");
    }
}

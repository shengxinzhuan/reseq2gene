//! `assembly --ploidy P`：多倍体的位点级等位召回（按倍性召回，绝不谎报）。
//!
//! 场景：用户声明样本倍性 P（三倍体/四倍体/高倍自交系……），希望每个参考
//! 位点按倍性召回多条等位拷贝。与 `--phase`（跨画布互斥归属、系谱连锁）正交：
//! 自多倍体**没有**跨 locus 的系谱信息，任何"P 套全基因组切片"都是随机连锁，
//! 所以本模式的产物是**位点级多等位 + 剂量表**，不假装跨位点相位。
//!
//! 证据 = purge 前的完整摆放集合：幸存摆放（[`TargetRegion::placements`]）∪
//! 被等位清理删除的 alt 快照（[`PurgeResult::purged`]，几何完整），因此
//! `--ploidy` 不改动 purge 本体。分簇判据：DNA 精确锚定、平移对齐、重叠
//! ≥ `min_overlap_bp` 且**零错配** → 同一分簇（union-find）；有错配 → 不同
//! 分簇（错配位点计数入账）；比对不可判（窗口不相交或低复杂度）→ 证据上
//! 无法区分，**合并**并如实记 `fragmented`。
//!
//! 体域（body）：深度积分、分簇剂量与共识域都限定在参考基因体
//! `[def.start+body_shrink, def.end−body_shrink]`（`body_shrink` 即 CLI 的
//! flank 扩展量）；侧翼共线性与位点拷贝数无关，只用于锚定，不入剂量——
//! 这是端到端夹具实测暴露的第一课（共线侧翼 4 份全深度，若计入则一切
//! 位点看起来等深）。体交叠 < `min_overlap_bp` 的摆放按无体证据丢弃。
//!
//! 同源共享池（homologous）：体域内与**真参考序列**重叠 ≥ `min_overlap_bp`
//! 且一致性 ≥ 0.995 的摆放 = 纯合内容（全部拷贝都在参考等位上，或者是参考
//! 等位本身）。参考窗口字节从 [`RefRecord`] 直取——**绝不能用
//! `TargetRegion.seq`**：它是摆放列投票的样本共识（杂合块投票不过线即 N，
//! 真等位臂反而和它逐位一致，把等位臂判成纯合——夹具实测第三课）。它**不参与分簇与合并级联**——共线内容零鉴别力，一旦入簇，
//! "不可判→合并"铁律会把多态位点的真等位一律塌平（夹具实测第二课）。
//! 池的剂量读数进 `homol` 列如实展示；池何时就是位点的全部真相（纯合位点
//! → 单分簇 `collapsed×d`）、何时与分簇读数矛盾（铁律 4 顶出 `ambig`），
//! 由下面两条联合裁决，池内容不冒充等位。
//!
//! 不谎报四律（逐条单测钉死）：
//! 1. **序列相同不可分**：一致拷贝天然是同一分簇，只出 1 条序列 +
//!    `collapsed×m` 剂量标注——覆盖证明"有几份"，证明不了"各自长啥样"；
//! 2. **剂量门槛**：分簇剂量 `d_i` = 簇内体域覆盖加权**平均深度 ÷ 单拷贝
//!    深度**（期望的整数份数）须 ≥ `min_dosage` 才计独立拷贝（默认 0.6，
//!    对齐多数投票 min_majority 的保守语义）。用平均而非窗口加权和：鉴别
//!    区只覆盖基因体一部分时，加权和把 2 份拷贝报成零点几份（丢份=谎报的
//!    另一向）；窗口加权读数保留为 `D` 专司铁律 4 交叉验证；
//! 3. **k ≤ P**：位点拷贝读数（Σ分簇剂量，纯合位点取池读数）超过 `P+0.5`
//!    即与声明矛盾 → `ambig`——6 条清楚的分簇 vs P=4 不会被静默截成 4 条
//!    "召回"（和必 ≥ 簇数，铁律 3/4 共同顶出矛盾；截断代码仅作防御带保留）；
//! 4. **整数化自洽**：`|Σ round(d_i) + 池补 − round(D)| ≥ 2` 判 `ambig`，只进表
//!    不出序列。池补 = `round(池) 与 (D−Σround) 取小`：池列与分簇列的交集在
//!    kmer 层面不可判，池最多补到窗口读数的缺口——交集不重复计（分簇饱和时
//!    池计 0），独立参考等位不漏计（缺口由池填），补不满仍差 ≥2 = 真有不可见
//!    拷贝源，判二义不出序列。
//!
//! 代表视图（`--ploidy` 默认输出；`--ploidy-all` 另加全量等位序列）：四律的复杂度是给记录者的，不是给读者的——[`write_ploidy_top2_multi`] 按位点把召回结果投影成"差距最大的一对"并定向（Recalled 取跨列差异最大对 [`top2_pair`]，再 [`order_sub`] 按到参考的逐列距离把近侧排成 sub1、远侧 sub2；
//! collapsed/single 只出一条、lowdepth/absence/ambig 不进表：视图不携带不可信结论）。距离（[`AllelePart::diff_ref`]）只在双方皆非 N 的列上计 Hamming，indel 即 N 不入账——是分歧的**下界参考**而非比对 pident；
//! 两列都不可比或距离相等时 [`order_sub`] 如实返回 tie，sub1 取序号小的，`sub_tie=1` 落表——定向武断的位点明写，不假装距离能定方向。这是按位点的局部标签，非全基因组分相的亚基因组：准确归属要拿 sub1/sub2 序列建多物种单基因树自证。
//! 纯投影层：不重算证据、不动主产物。
//!
//! 剂量标尺自校准：二倍体先验（λ/2）在自多倍体样本上系统性低估拷贝数
//! （直根三倍体的覆盖峰在 3c，按 2D/λ 会得 2≠3），故单拷贝深度
//! `λ̂ := q75(有证据位点的体域**列均深**) / P`——列均深对覆盖宽度免疫（臂只
//! 盖分歧块不再拉低标定），上四分位对缺失（PAV 把中位数往下拉）稳健，上凸污染由
//! 铁律 3 的 ambig 上界兜住。位点窗口读数
//! `D = 体域列均深 ÷ λ̂`（多等位共列积分天然求和；与 `dup_dosage` 同族同量纲，
//! λ 为多倍体自校准值已注明）。深度不足判 `lowdepth`（<0.6·P）/`absence`
//! （<0.25·P），缺失不虚构。

use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::Path;
use std::time::Instant;

use reseq_common::error::CommonError;

use crate::allele::{identity_on_seqs, pair_identity, perfect_match_at_shift, PurgeResult};
use crate::builder::revcomp_seq;
use crate::localasm::LocalAsmEvidence;
use crate::target::{DupAnnotation, PlacementSource, TargetPlacement, TargetRegion};
use crate::types::Unitig;

/// 召回参数（由 CLI 从 `--ploidy` / `--ploidy-min-dosage` 装配）。
#[derive(Debug, Clone, Copy)]
pub struct PloidyParams {
    /// 声明倍性 P（3–16；二倍体即默认管线，不开此门）。
    pub ploidy: usize,
    /// 独立拷贝的最低剂量（铁律 2）。
    pub min_dosage: f64,
    /// 可比对重叠下限（bp），同 purge 的 allele_min_bp 语义。
    pub min_overlap_bp: usize,
    /// 短 contig 证据下限（bp；0 = 关闭，保持旧口径）：长度低于
    /// `min_overlap_bp` 但 ≥ 本值的 contig，只要**整条**落在体域内（交叠 = 全长）
    /// 即可入证据；与任何摆放/参考比对时有效重叠下限也降到本值。用于混合池
    /// 短片段（N50 远低于 60bp）与短基因；区域级旧视图保持 0 不变。
    pub short_overlap_bp: usize,
    /// 短证据门仅对体域长度 ≤ 本值的基因开启（bp；0 = 不限制）。长基因里
    /// 数十 bp 碎片成百上千，全量参与两两比较会组合爆炸；默认只服务短基因。
    pub short_gene_max_bp: usize,
    /// 参考同源池考据（opt-in）：lowdepth 候选若同源摆放覆盖了区分列并支持
    /// 参考碱基，则把参考样共识作为独立等位入簇参与四律（默认 false 旧行为）。
    pub ref_allele: bool,
    /// read-backed 参考等位 fallback（opt-in）：同源 contig 区分列覆盖不足时，
    /// 用锚定 reads 逐列参考碱基/非参考共识碱基支持比估参考等位剂量。
    pub read_ref: bool,
    /// pan 联合倍性抽取模式：按 owner 过滤证据并返回全部簇 + 同源池（供跨画布联合裁决）。
    pub pan_extract: bool,
    /// 对齐允许的坐标微调（bp），吸收小 indel。
    pub max_shift: i64,
    /// 分簇共识列投票多数阈值（同 target 主共识制式）。
    pub min_majority: f64,
    /// 低复杂度门（8-mer 多样性），同 purge；不过门的比对视为不可判。
    pub min_complexity: f64,
    /// 体域收缩量 = CLI flank 扩展量（0 = 整窗即体域）；深度/剂量/共识只在
    /// `[start+shrink, end−shrink]` 内计。收缩后体 < 60bp 时退回整窗。
    pub body_shrink: i64,
}

impl Default for PloidyParams {
    fn default() -> Self {
        PloidyParams {
            ploidy: 4,
            min_dosage: 0.6,
            min_overlap_bp: 60,
            short_overlap_bp: 0,
            short_gene_max_bp: 0,
            ref_allele: false,
            read_ref: false,
            pan_extract: false,
            max_shift: 10,
            min_majority: 0.6,
            min_complexity: 0.5,
            body_shrink: 0,
        }
    }
}

/// 只读 contig 视图：主 cDBG unitig 表 + 可选局部组装 contig 表（ploidy
/// 额外证据，索引 = main.len() + extra 下标）。避免为多来源证据克隆整张
/// unitig 表。
pub struct ContigRefs<'a> {
    pub main: &'a [Unitig],
    pub extra: &'a [Unitig],
}

impl<'a> ContigRefs<'a> {
    pub fn new(main: &'a [Unitig], extra: &'a [Unitig]) -> Self {
        Self { main, extra }
    }
    #[inline]
    pub fn get(&self, idx: usize) -> &Unitig {
        if idx < self.main.len() {
            &self.main[idx]
        } else {
            &self.extra[idx - self.main.len()]
        }
    }
}

/// 判定档（`#ploidy v1` 的 verdict 列）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// 召回 ≥2 条有区分证据（跨簇错配位点）的等位。
    Recalled,
    /// 单一分簇但剂量 >1.5：一致拷贝塌缩，如实报份数、不出多份序列。
    Collapsed,
    /// 单拷贝。
    Single,
    /// 位点拷贝读数 < 0.6·P：缺份如实报（PAV/低覆盖不可分）。
    LowDepth,
    /// 位点拷贝读数 < 0.25·P：判缺失，零拷贝。
    Absence,
    /// 铁律 3/4 触发：只进表不出序列。
    Ambig,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::Recalled => "recalled",
            Verdict::Collapsed => "collapsed",
            Verdict::Single => "single",
            Verdict::LowDepth => "lowdepth",
            Verdict::Absence => "absence",
            Verdict::Ambig => "ambig",
        }
    }
}

/// 一个等位分簇（位点窗口内的一条可区分拷贝，或塌缩/碎片合并后的一致拷贝组）。
#[derive(Debug, Clone)]
pub struct AllelePart {
    /// 成员 contig（去重升序）。
    pub contigs: Vec<usize>,
    /// len 加权覆盖深度合计（原始量纲）。
    pub depth: f64,
    /// 剂量 d = 列均深 / λ̂（期望为整数份数）。
    pub dosage: f64,
    /// 与其他分簇的错配位点合计（区分证据量）。
    pub het_sites: usize,
    /// 含"不可判→合并"关系（碎片链，连锁未经证据验证）。
    pub fragmented: bool,
    /// 分簇列投票共识；仅 `recalled` 的分簇产出，其余 None。
    pub consensus: Option<Vec<u8>>,
    /// 共识与真参考窗口的逐列 Hamming（仅两列皆非 N 才计分；indel 在网格上
    /// 表现为 N、不计入——这是分歧的下界参考，不是比对 pident）。仅
    /// `recalled` 且参考可比时非零，其余 0。G7 sub1/sub2 排序键。
    pub diff_ref: usize,
    /// `diff_ref` 的可比列数（0 = 该分簇与参考无从计分，排序视同打平）。
    pub ref_cmp: usize,
}

/// 一个位点的召回结果。
#[derive(Debug, Clone)]
pub struct LocusRecall {
    pub region: usize,
    pub verdict: Verdict,
    /// 计入召回的等位分簇数（铁律 3 截断后）。
    pub n_alleles: usize,
    /// 位点拷贝读数（分簇剂量和；纯合位点 = 同源池读数；无分簇时退回窗口
    /// 读数 D/λ̂）。
    pub dosage_total: f64,
    /// 同源共享内容剂量读数（≈拷贝数；池被当作唯一分簇消费时为 0）。
    pub homol_d: f64,
    /// 保留分簇（剂量降序，A1 = 最高）。
    pub parts: Vec<AllelePart>,
    pub n_direct: usize,
    pub n_purged: usize,
}

/// 内部证据项：摆放几何 + 来源类。
#[derive(Clone)]
struct Ev {
    pl: TargetPlacement,
    purged: bool,
    /// 原始 region.placements 下标（read 连锁边对账用；purged/extra = MAX）。
    pidx: u32,
}

#[inline]
fn is_dna_ev(e: &Ev) -> bool {
    matches!(e.pl.source, PlacementSource::Dna)
}

#[inline]
fn is_dose_ev(e: &Ev) -> bool {
    // spliced 只影响 presence/列投票，不进 ploidy 剂量规则。
    !matches!(e.pl.source, PlacementSource::Spliced)
}

#[inline]
fn bidx(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 体域（region 局部坐标）：窗口按 `body_shrink` 两端收缩；收缩过度退回整窗。
/// 体域覆盖列并集长度（调用方负责先裁好区间）。
fn cov_union(ivs: Vec<(i64, i64)>) -> i64 {
    let mut ivs = ivs;
    ivs.sort_unstable();
    let mut bp: i64 = 0;
    let mut cur: Option<(i64, i64)> = None;
    for iv in ivs {
        match cur {
            Some((a, b)) if iv.0 <= b => cur = Some((a, b.max(iv.1))),
            _ => {
                if let Some((a, b)) = cur {
                    bp += b - a;
                }
                cur = Some(iv);
            }
        }
    }
    if let Some((a, b)) = cur {
        bp += b - a;
    }
    bp
}

fn body_span_win(win: i64, p: &PloidyParams) -> (i64, i64) {
    let s = p.body_shrink.max(0);
    if win - 2 * s >= p.min_overlap_bp as i64 {
        (s, win - s)
    } else {
        (0, win)
    }
}

fn body_span(reg: &TargetRegion, p: &PloidyParams) -> (i64, i64) {
    body_span_win(reg.def.end - reg.def.start, p)
}

/// 单条摆放进入证据所需的体域交叠下限：长 contig 仍要求 `min_overlap_bp`；
/// 开启短证据门（`short_overlap_bp > 0`）时，短 contig 要求整条落在体域内
/// （交叠 = 全长）且长度 ≥ 短证据下限；过短的 contig（< 短证据下限）返回
/// 不可能达到的值（丢弃）。
fn ev_min_overlap(pl_len: usize, p: &PloidyParams) -> i64 {
    if p.short_overlap_bp == 0 || pl_len >= p.min_overlap_bp {
        return p.min_overlap_bp as i64;
    }
    if pl_len < p.short_overlap_bp {
        return i64::MAX / 4;
    }
    pl_len as i64
}

/// 两条摆放/参考窗的可比重叠下限：长-长仍用 `min_overlap_bp`；任一方是
/// 短 contig（< `min_overlap_bp`）时用 `short_overlap_bp`（0 = 旧口径）。
fn pair_min_overlap(a_len: usize, b_len: usize, p: &PloidyParams) -> usize {
    if p.short_overlap_bp == 0 {
        p.min_overlap_bp
    } else if a_len.min(b_len) < p.min_overlap_bp {
        p.short_overlap_bp
    } else {
        p.min_overlap_bp
    }
}

/// 摆放与体域 [lo,hi) 的交叠长度（region 局部坐标，防出体部分计深度）。
fn bclip(pl: &TargetPlacement, lo: i64, hi: i64) -> f64 {
    ((pl.start + pl.len as i64).min(hi) - pl.start.max(lo)).max(0) as f64
}

/// 摆放与参考窗序列的同源性：体域交叠内平移对齐一致度 ≥0.995 且有效碱基
/// ≥ `min_overlap_bp` → 纯合内容（所有拷贝都在参考等位上）。
/// `refwin` = 真参考窗口字节（0 基 = def.start）。注意不是 `TargetRegion.seq`
/// （那是样本列投票共识，杂合区自我相似会把等位臂误判成纯合）。
fn homologous(
    u: &Unitig,
    pl: &TargetPlacement,
    refwin: &[u8],
    lo: i64,
    hi: i64,
    p: &PloidyParams,
) -> bool {
    let req = ev_min_overlap(pl.len, p);
    if !matches!(pl.source, PlacementSource::Dna) || bclip(pl, lo, hi) < req as f64 {
        return false;
    }
    let s0 = lo.max(0) as usize;
    let s1 = (hi as usize).min(refwin.len());
    if s1 <= s0 {
        return false;
    }
    // 参考序列无复杂度概念之外的比对通道：复用同一 pair_identity 对齐核心，
    // 但不拷贝/包装整个参考体域窗口（旧实现每个摆放都复制一条虚拟 Unitig）。
    let pair_min = pair_min_overlap(pl.len, s1 - s0, p);
    let a_seq: std::borrow::Cow<'_, [u8]> = if pl.flip {
        std::borrow::Cow::Owned(revcomp_seq(&u.seq))
    } else {
        std::borrow::Cow::Borrowed(&u.seq[..])
    };
    let rwin = &refwin[s0..s1];
    // 最快路径：常见摆放与参考在 shift=0 逐碱基完全一致（含 N 位点不计）。
    // 此时最优 identity=1，且任意其他 shift 不可能给出更低的最终判定：
    // 即使别的 shift 也满分，其 valid 必须更大才会替换，仍 ≥ pair_min。
    if perfect_match_at_shift(
        &a_seq,
        pl.start,
        pl.len,
        rwin,
        s0 as i64,
        s1 - s0,
        0,
        pair_min,
    ) {
        return true;
    }
    match identity_on_seqs(
        &a_seq,
        pl.start,
        pl.len,
        rwin,
        s0 as i64,
        s1 - s0,
        0.0,
        pair_min,
        p.max_shift,
    ) {
        Some((ident, valid, _)) => valid >= pair_min && ident >= 0.995,
        None => false,
    }
}

fn uf_find(uf: &mut [usize], mut x: usize) -> usize {
    while uf[x] != x {
        let p = uf[uf[x]];
        uf[x] = p;
        x = p;
    }
    x
}

fn uf_union(uf: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (uf_find(uf, a), uf_find(uf, b));
    if ra != rb {
        // 树根取小者：与联合顺序无关，保证确定性。
        uf[ra.max(rb)] = ra.min(rb);
    }
}

/// 收集单 region 的完整证据集（幸存 ∪ purged 快照）。
fn gather_ev(
    regions: &[TargetRegion],
    ri: usize,
    purged_by_region: &[&[usize]],
    purge: &PurgeResult,
) -> Vec<Ev> {
    let mut ev: Vec<Ev> = regions[ri]
        .placements
        .iter()
        .enumerate()
        .map(|(pi, pl)| Ev {
            pl: pl.clone(),
            purged: false,
            pidx: pi as u32,
        })
        .collect();
    for &pi in purged_by_region[ri] {
        let pp = &purge.purged[pi];
        ev.push(Ev {
            pl: pp.placement.clone(),
            purged: true,
            pidx: u32::MAX,
        });
    }
    // 行序 = (起点, 长度降序, contig)：分簇与合并迭代与输入顺序无关。
    ev.sort_by_key(|e| (e.pl.start, std::cmp::Reverse(e.pl.len), e.pl.contig));
    ev
}

/// 全位点召回。返回 `(逐 region 结果, λ̂)`：两遍制——先扫每点列均深定
/// 标尺（q75/P，k-mer 覆盖量纲），再逐点分簇判定。`coverage_peak_fallback`：有证据位点
/// 少于 3 个时退回 λ/2 先验（λ 未知则 1.0，表内如实低深度）。
/// `refwin(i)` 提供第 i 个 region 的真参考窗口字节（同源池比对专用；返回
/// None = 无参考可比，同源池语义关闭）。**不可**用 `regions[i].seq` 代替：
/// 那是摆放列投票的样本共识，杂合位点上等位臂与它逐位一致会被误判纯合。
pub fn recall_regions(
    regions: &[TargetRegion],
    purge: &PurgeResult,
    contigs: &[Unitig],
    p: &PloidyParams,
    coverage_peak_fallback: f64,
    refwin: impl Fn(usize) -> Option<Vec<u8>>,
) -> (Vec<LocusRecall>, f64) {
    let crefs = ContigRefs::new(contigs, &[]);
    // purged 按 region 预分组（一次线性扫描）。
    let mut by_region: Vec<Vec<usize>> = vec![Vec::new(); regions.len()];
    for (i, pp) in purge.purged.iter().enumerate() {
        if pp.region < regions.len() {
            by_region[pp.region].push(i);
        }
    }
    let refs: Vec<&[usize]> = by_region.iter().map(Vec::as_slice).collect();

    // pass 1：每点体域**列均深**（÷证据覆盖列并集，见模块文档铁律 4 注）：
    // 只覆盖分歧块的位点按全体域折算会系统性低估深度、污染标定。
    let mut depths: Vec<f64> = Vec::with_capacity(regions.len());
    for ri in 0..regions.len() {
        let ev = gather_ev(regions, ri, &refs, purge);
        let (bl, bh) = body_span(&regions[ri], p);
        let mut total = 0.0f64;
        let mut ivs: Vec<(i64, i64)> = Vec::new();
        for e in &ev {
            let w = bclip(&e.pl, bl, bh);
            if w < p.min_overlap_bp as f64 {
                continue;
            }
            total += crefs.get(e.pl.contig).cov_mean * w;
            ivs.push((e.pl.start.max(bl), (e.pl.start + e.pl.len as i64).min(bh)));
        }
        depths.push(match cov_union(ivs) {
            u if u > 0 => total / u as f64,
            _ => 0.0,
        });
    }
    let mut nz: Vec<f64> = depths.iter().copied().filter(|d| *d > 0.0).collect();
    let lam_est = if nz.len() >= 2 {
        nz.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
        // nearest-rank q75：小样本偏上取值，宁高估单拷贝深度（分簇剂量偏小
        // → 少报方向）也不低估（→ 多报方向）。
        let q75 = nz[(nz.len() as f64 * 0.75).ceil() as usize - 1];
        q75 / p.ploidy as f64
    } else if coverage_peak_fallback > 0.0 {
        coverage_peak_fallback / 2.0
    } else {
        1.0
    };

    // pass 2：逐点召回。
    let mut out = Vec::with_capacity(regions.len());
    for ri in 0..regions.len() {
        let ev = gather_ev(regions, ri, &refs, purge);
        let rw = refwin(ri);
        let mut rec = recall_one(
            ri,
            &ev,
            &crefs,
            regions[ri].def.end - regions[ri].def.start,
            rw.as_deref(),
            lam_est,
            p,
            None,
            &[],
        );
        // 召回成功后补分簇共识（Recalled 才有序列，口径见 write 侧）。
        if rec.verdict == Verdict::Recalled {
            let (bl, bh) = body_span(&regions[ri], p);
            // G7：共识落盘顺带算到真参考的逐列距离（sub1/sub2 排序键；refwin
            // 就在此处，零额外比对）。切片与共识同在区域局部坐标网格上。
            let rsl = rw.as_deref().map(|w| {
                let a = bl.max(0) as usize;
                let b = (bh as usize).min(w.len()).max(a);
                &w[a..b]
            });
            for pt in rec.parts.iter_mut() {
                if pt.consensus.is_none() {
                    pt.consensus = Some(part_consensus(pt, &ev, &crefs, bl, bh, p.min_majority));
                }
                if let (Some(cs), Some(rs)) = (&pt.consensus, rsl) {
                    let (d, n) = diff_vs_ref(cs, rs);
                    pt.diff_ref = d;
                    pt.ref_cmp = n;
                }
            }
        }
        out.push(rec);
    }
    (out, lam_est)
}

/// 基因级 locus 元数据（`recall_gene_regions` 输出，与召回表同序）。
#[derive(Debug, Clone)]
pub struct GeneLocusMeta {
    /// 基因名（GFF Name/ID 解析后的 raw gene name；重名去重在 writer meta 里做）。
    pub gene: String,
    pub seqid_idx: usize,
    /// 基因体参考坐标（0 基、半开）。
    pub start: i64,
    pub end: i64,
    /// 所属（合并后）region 下标。
    pub region: usize,
}

#[derive(Clone)]
struct GeneSlot {
    meta: usize,
    lo: i64,
    hi: i64,
    hap: Option<usize>,
}

/// 把某 region 的 placements + purged 快照按基因体 overlap 分派到该 region 的
/// 各基因 locus（局部坐标 rebase 到基因起点）。多候选：dup_hap 归属优先 →
/// 最大 overlap ≥2× 次大则归最大者 → 否则归全部并列最大者。
#[allow(clippy::too_many_arguments)]
fn assign_region_gene_ev(
    slots: &[GeneSlot],
    placements: &[TargetPlacement],
    extra_placements: &[TargetPlacement],
    extra_off: usize,
    purged_idx: &[usize],
    purge: &PurgeResult,
    p: &PloidyParams,
    owner: Option<(&[u32], usize)>,
) -> Vec<Vec<Ev>> {
    let mut out: Vec<Vec<Ev>> = vec![Vec::new(); slots.len()];
    let push_one = |pl: &TargetPlacement,
                    is_purged: bool,
                    off: usize,
                    pidx: u32,
                    is_extra: bool,
                    out: &mut Vec<Vec<Ev>>| {
        if let Some((owner, canvas)) = owner {
            if is_extra || pl.contig >= owner.len() || owner[pl.contig] != canvas as u32 {
                return;
            }
        }
        let ps = pl.start;
        let pe = pl.start + pl.len as i64;
        let min_ov = ev_min_overlap(pl.len, p);
        let is_short = pl.len < p.min_overlap_bp;
        let mut cands: Vec<(usize, i64)> = Vec::new();
        for (si, s) in slots.iter().enumerate() {
            if is_short
                && p.short_overlap_bp > 0
                && p.short_gene_max_bp > 0
                && (s.hi - s.lo) > p.short_gene_max_bp as i64
            {
                continue; // 短证据门只服务短基因，长基因不接收短 contig
            }
            let ov = pe.min(s.hi) - ps.max(s.lo);
            if ov >= min_ov {
                cands.push((si, ov));
            }
        }
        if cands.is_empty() {
            return;
        }
        let chosen: Vec<usize> = if cands.len() == 1 {
            vec![cands[0].0]
        } else {
            let hap_hits: Vec<(usize, i64)> = cands
                .iter()
                .copied()
                .filter(|(si, _)| slots[*si].hap == Some(pl.contig))
                .collect();
            if !hap_hits.is_empty() {
                // dup 归属优先：命中的成员独占（多命中取 overlap 最大、序号最小）。
                let best = hap_hits
                    .iter()
                    .max_by_key(|(si, ov)| (*ov, std::cmp::Reverse(*si)))
                    .map(|c| c.0)
                    .unwrap_or(cands[0].0);
                vec![best]
            } else {
                let max_ov = cands.iter().map(|c| c.1).max().unwrap_or(0);
                let second = cands
                    .iter()
                    .map(|c| c.1)
                    .filter(|&o| o < max_ov)
                    .max()
                    .unwrap_or(0);
                let ties: Vec<usize> = cands
                    .iter()
                    .filter(|c| c.1 == max_ov)
                    .map(|c| c.0)
                    .collect();
                if ties.len() == 1 && max_ov >= 2 * second {
                    vec![ties[0]]
                } else {
                    ties
                }
            }
        };
        for si in chosen {
            let s = &slots[si];
            let mut p2 = pl.clone();
            p2.contig = pl.contig + off;
            p2.start = pl.start - s.lo;
            out[si].push(Ev {
                pl: p2,
                purged: is_purged,
                pidx,
            });
        }
    };
    for (pi, pl) in placements.iter().enumerate() {
        push_one(pl, false, 0, pi as u32, false, &mut out);
    }
    for pl in extra_placements {
        push_one(pl, false, extra_off, u32::MAX, true, &mut out);
    }
    for &pi in purged_idx {
        push_one(
            &purge.purged[pi].placement,
            true,
            0,
            u32::MAX,
            false,
            &mut out,
        );
    }
    for v in out.iter_mut() {
        v.sort_by_key(|e| (e.pl.start, std::cmp::Reverse(e.pl.len), e.pl.contig));
    }
    out
}

/// 基因级位点召回：每个基因一个 locus（体域 = 基因体，强制 `body_shrink=0`），
/// 证据按基因体坐标切分（多候选归属见 [`assign_region_gene_ev`]；`dup` 提供
/// 成员的 `hap` 时其 contig 归属优先）。规则/λ̂ 估计与 [`recall_regions`] 相同，
/// 返回 `(基因元数据, 召回表, λ̂)`，三者同序；`LocusRecall.region` = 基因 locus
/// 下标（供 meta writer 索引）。
#[allow(clippy::too_many_arguments)]
pub fn recall_gene_regions(
    regions: &[TargetRegion],
    purge: &PurgeResult,
    contigs: &[Unitig],
    extra: Option<&LocalAsmEvidence>,
    p: &PloidyParams,
    coverage_peak_fallback: f64,
    refwin_gene: impl Fn(usize, i64, i64) -> Option<Vec<u8>>,
    dup: Option<&DupAnnotation>,
) -> (Vec<GeneLocusMeta>, Vec<LocusRecall>, f64) {
    let (metas, recalls, lam_est, _) = recall_gene_regions_impl(
        regions,
        purge,
        contigs,
        extra,
        p,
        coverage_peak_fallback,
        refwin_gene,
        dup,
        GeneRecallOpts::default(),
    );
    (metas, recalls, lam_est)
}

/// pan 联合倍性 pass-1：按 contig owner 过滤证据后返回每基因原始列均深
/// （不做召回；λ̂ 由调用方跨画布汇总估计）。
#[allow(clippy::too_many_arguments)]
pub fn gene_depths_pan(
    regions: &[TargetRegion],
    purge: &PurgeResult,
    contigs: &[Unitig],
    p: &PloidyParams,
    owner_canvas: usize,
    owner: &[u32],
) -> (Vec<GeneLocusMeta>, Vec<f64>) {
    let opts = GeneRecallOpts {
        owner: Some((owner, owner_canvas)),
        lam_override: None,
        mode: GeneRecallMode::DepthsOnly,
    };
    let (metas, _, _, depths) = recall_gene_regions_impl(
        regions,
        purge,
        contigs,
        None,
        p,
        0.0,
        |_, _, _| None::<Vec<u8>>,
        None,
        opts,
    );
    (metas, depths)
}

/// pan 联合倍性 pass-2：owner 过滤 + 外部 λ 标定，返回每个基因的全部等位簇
/// （含同源池作为参考样簇，共识已生成；不做单画布四律裁决）。
#[allow(clippy::too_many_arguments)]
pub fn recall_gene_parts_pan(
    regions: &[TargetRegion],
    purge: &PurgeResult,
    contigs: &[Unitig],
    p: &PloidyParams,
    lam_cov: f64,
    refwin_gene: impl Fn(usize, i64, i64) -> Option<Vec<u8>>,
    dup: Option<&DupAnnotation>,
    owner_canvas: usize,
    owner: &[u32],
) -> (Vec<GeneLocusMeta>, Vec<LocusRecall>) {
    let opts = GeneRecallOpts {
        owner: Some((owner, owner_canvas)),
        lam_override: Some(lam_cov),
        mode: GeneRecallMode::ExtractParts,
    };
    let (metas, recalls, _, _) = recall_gene_regions_impl(
        regions,
        purge,
        contigs,
        None,
        p,
        0.0,
        refwin_gene,
        dup,
        opts,
    );
    (metas, recalls)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum GeneRecallMode {
    Full,
    DepthsOnly,
    ExtractParts,
}

#[derive(Clone, Copy)]
struct GeneRecallOpts<'a> {
    owner: Option<(&'a [u32], usize)>,
    lam_override: Option<f64>,
    mode: GeneRecallMode,
}

impl Default for GeneRecallOpts<'_> {
    fn default() -> Self {
        Self {
            owner: None,
            lam_override: None,
            mode: GeneRecallMode::Full,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn recall_gene_regions_impl<F>(
    regions: &[TargetRegion],
    purge: &PurgeResult,
    contigs: &[Unitig],
    extra: Option<&LocalAsmEvidence>,
    p: &PloidyParams,
    coverage_peak_fallback: f64,
    refwin_gene: F,
    dup: Option<&DupAnnotation>,
    opts: GeneRecallOpts<'_>,
) -> (Vec<GeneLocusMeta>, Vec<LocusRecall>, f64, Vec<f64>)
where
    F: Fn(usize, i64, i64) -> Option<Vec<u8>>,
{
    let t_impl = Instant::now();
    let extra = if opts.owner.is_some() { None } else { extra };
    let extra_unitigs: &[Unitig] = extra.map(|e| e.unitigs.as_slice()).unwrap_or(&[]);
    let crefs = ContigRefs::new(contigs, extra_unitigs);
    let extra_off = contigs.len();
    let mut p_gene = PloidyParams {
        body_shrink: 0,
        ..*p
    };
    if opts.mode == GeneRecallMode::ExtractParts {
        p_gene.pan_extract = true;
    }
    let p = &p_gene;
    let p_strict = PloidyParams {
        short_overlap_bp: 0,
        ..*p
    };
    // purged 按 region 预分组（一次线性扫描）。
    let mut by_region: Vec<Vec<usize>> = vec![Vec::new(); regions.len()];
    for (i, pp) in purge.purged.iter().enumerate() {
        if pp.region < regions.len() {
            by_region[pp.region].push(i);
        }
    }
    // 预建每 region 的基因 slot 与全局元数据。
    let mut metas: Vec<GeneLocusMeta> = Vec::new();
    let mut slots_by_region: Vec<Vec<GeneSlot>> = Vec::with_capacity(regions.len());
    for (ri, reg) in regions.iter().enumerate() {
        let mut slots: Vec<GeneSlot> = Vec::with_capacity(reg.def.genes.len());
        for g in &reg.def.genes {
            let lo = g.start - reg.def.start;
            let hi = g.end - reg.def.start;
            let meta = metas.len();
            metas.push(GeneLocusMeta {
                gene: g.name.clone(),
                seqid_idx: reg.def.seqid_idx,
                start: g.start,
                end: g.end,
                region: ri,
            });
            let hap = dup.and_then(|d| d.hap.get(&(ri, g.name.clone())).copied());
            slots.push(GeneSlot { meta, lo, hi, hap });
        }
        slots_by_region.push(slots);
    }
    // pass 1：每基因体域列均深（与 recall_regions 同一公式/同一 q75 标定）。
    let mut depths = vec![0.0f64; metas.len()];
    let t_pass1 = Instant::now();
    if opts.mode != GeneRecallMode::ExtractParts {
        for (ri, reg) in regions.iter().enumerate() {
            let slots = &slots_by_region[ri];
            if slots.is_empty() {
                continue;
            }
            let assigned = assign_region_gene_ev(
                slots,
                &reg.placements,
                &[],
                0,
                &by_region[ri],
                purge,
                p,
                opts.owner,
            );
            for (si, s) in slots.iter().enumerate() {
                let ev = &assigned[si];
                let win = s.hi - s.lo;
                let (bl, bh) = body_span_win(win, &p_strict);
                let mut total = 0.0f64;
                let mut ivs: Vec<(i64, i64)> = Vec::new();
                for e in ev {
                    let w = bclip(&e.pl, bl, bh);
                    if w < ev_min_overlap(e.pl.len, &p_strict) as f64 {
                        continue;
                    }
                    total += crefs.get(e.pl.contig).cov_mean * w;
                    ivs.push((e.pl.start.max(bl), (e.pl.start + e.pl.len as i64).min(bh)));
                }
                depths[s.meta] = match cov_union(ivs) {
                    u if u > 0 => total / u as f64,
                    _ => 0.0,
                };
            }
        }
    }
    let pass1_secs = t_pass1.elapsed().as_secs_f64();
    let mut nz: Vec<f64> = depths.iter().copied().filter(|d| *d > 0.0).collect();
    let lam_est = if opts.mode == GeneRecallMode::ExtractParts {
        opts.lam_override.unwrap_or(1.0)
    } else if nz.len() >= 2 {
        nz.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
        let q75 = nz[(nz.len() as f64 * 0.75).ceil() as usize - 1];
        q75 / p.ploidy as f64
    } else if coverage_peak_fallback > 0.0 {
        coverage_peak_fallback / 2.0
    } else {
        1.0
    };
    if opts.mode == GeneRecallMode::DepthsOnly {
        return (metas, Vec::new(), lam_est, depths);
    }
    // pass 2：逐基因召回 + 共识/diff_ref（与 recall_regions 相同）。
    let t_pass2 = Instant::now();
    let mut recalls: Vec<LocusRecall> = Vec::with_capacity(metas.len());
    for (ri, reg) in regions.iter().enumerate() {
        let slots = &slots_by_region[ri];
        if slots.is_empty() {
            continue;
        }
        let assigned = assign_region_gene_ev(
            slots,
            &reg.placements,
            &[],
            0,
            &by_region[ri],
            purge,
            p,
            opts.owner,
        );
        let extra_reg = extra
            .and_then(|e| e.placements.get(ri))
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        let assigned_extra = if extra_reg.is_empty() {
            Vec::new()
        } else {
            assign_region_gene_ev(slots, &[], extra_reg, extra_off, &[], purge, p, opts.owner)
        };
        let read_region = extra
            .and_then(|e| e.read_cols.as_ref())
            .and_then(|rc| rc.region_cols(ri))
            .filter(|d| !d.is_empty());
        let phase_region = extra
            .and_then(|e| e.phase_links.get(ri))
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        for (si, s) in slots.iter().enumerate() {
            let win = s.hi - s.lo;
            let (bl, bh) = body_span_win(win, p);
            // 旧口径严格证据（≥ min_overlap_bp）：只要存在就完全沿用旧证据集，
            // 保住基线已判定的基因逐字节不变；局部组装 contig 证据补严格主证据
            // 为空的基因；短 contig 证据最后兜底（仅短基因，且需两者皆空）。
            let strict_owned: Option<Vec<Ev>> =
                if assigned[si].iter().any(|e| e.pl.len < p.min_overlap_bp) {
                    Some(
                        assigned[si]
                            .iter()
                            .filter(|e| bclip(&e.pl, bl, bh) >= p.min_overlap_bp as f64)
                            .cloned()
                            .collect(),
                    )
                } else {
                    None
                };
            let strict: &[Ev] = strict_owned.as_deref().unwrap_or(&assigned[si]);
            let has_strict = !strict.is_empty();
            let extra_ev: &[Ev] = if assigned_extra.is_empty() {
                &[]
            } else {
                &assigned_extra[si]
            };
            let short_enabled = p.short_overlap_bp > 0
                && (p.short_gene_max_bp == 0 || win <= p.short_gene_max_bp as i64);
            let (ev, p_use): (&[Ev], &PloidyParams) = if has_strict {
                (strict, &p_strict)
            } else if !extra_ev.is_empty() {
                (extra_ev, &p_strict)
            } else if short_enabled {
                (&assigned[si], p)
            } else {
                (strict, &p_strict)
            };
            let meta = &metas[s.meta];
            let rw = refwin_gene(meta.seqid_idx, meta.start, meta.end);
            let rv = read_region.map(|data| ReadColsView { data, off: s.lo });
            let mut read_links: Vec<(u32, u32)> = Vec::new();
            if !phase_region.is_empty() && ev.len() >= 2 {
                let mut pidx_map: HashMap<u32, u32> = HashMap::with_capacity(ev.len());
                for (ei, e) in ev.iter().enumerate() {
                    if e.pidx != u32::MAX {
                        pidx_map.insert(e.pidx, ei as u32);
                    }
                }
                for &(a, b) in phase_region {
                    if let (Some(&ia), Some(&ib)) = (pidx_map.get(&a), pidx_map.get(&b)) {
                        if ia != ib {
                            read_links.push(if ia < ib { (ia, ib) } else { (ib, ia) });
                        }
                    }
                }
                read_links.sort_unstable();
                read_links.dedup();
            }
            let mut rec = recall_one(
                s.meta,
                ev,
                &crefs,
                win,
                rw.as_deref(),
                lam_est,
                p_use,
                rv,
                &read_links,
            );
            if rec.verdict == Verdict::Recalled || p_use.pan_extract {
                let (bl, bh) = body_span_win(win, p_use);
                let rsl = rw.as_deref().map(|w| {
                    let a = bl.max(0) as usize;
                    let b = (bh as usize).min(w.len()).max(a);
                    &w[a..b]
                });
                for pt in rec.parts.iter_mut() {
                    if pt.consensus.is_none() {
                        pt.consensus =
                            Some(part_consensus(pt, ev, &crefs, bl, bh, p_use.min_majority));
                    }
                    if let (Some(cs), Some(rs)) = (&pt.consensus, rsl) {
                        let (d, n) = diff_vs_ref(cs, rs);
                        pt.diff_ref = d;
                        pt.ref_cmp = n;
                    }
                }
            }
            recalls.push(rec);
        }
    }
    if std::env::var_os("RESEQ_DEBUG_TIMINGS").is_some() {
        eprintln!(
            "[reseq2gene] ploidy-genecall: pass1={:.2}s pass2={:.2}s total={:.2}s",
            pass1_secs,
            t_pass2.elapsed().as_secs_f64(),
            t_impl.elapsed().as_secs_f64()
        );
    }
    (metas, recalls, lam_est, depths)
}

/// 分簇列投票共识：只统计该分簇成员摆放，体域内逐列多数否则 N（同主共识
/// 制式，但**不含 gapfill/local-asm 补洞层**——等位序列只由直接摆放证据投票）。
fn part_consensus(
    part: &AllelePart,
    ev: &[Ev],
    contigs: &ContigRefs<'_>,
    lo: i64,
    hi: i64,
    min_majority: f64,
) -> Vec<u8> {
    let len = (hi - lo).max(0) as usize;
    let mut counts: Vec<[u32; 4]> = vec![[0u32; 4]; len];
    let part_contigs: HashSet<usize> = part.contigs.iter().copied().collect();
    for e in ev {
        if !part_contigs.contains(&e.pl.contig) || !is_dna_ev(e) {
            continue;
        }
        let u = contigs.get(e.pl.contig);
        let s: std::borrow::Cow<'_, [u8]> = if e.pl.flip {
            std::borrow::Cow::Owned(revcomp_seq(&u.seq))
        } else {
            std::borrow::Cow::Borrowed(&u.seq[..])
        };
        // 与 target 主投影同一口径：spliced 等部分块 placement 只吃
        // qstart..qstart+len 切片，不能把整条 contig 重复投到参考区间。
        let q0 = e.pl.qstart.min(s.len());
        let q1 = e.pl.qstart.saturating_add(e.pl.len).min(s.len());
        let seg = &s[q0..q1];
        for (i, &b) in seg.iter().enumerate() {
            let rp = e.pl.start + i as i64 - lo;
            if rp < 0 || rp >= len as i64 {
                continue;
            }
            if let Some(bi) = bidx(b) {
                counts[rp as usize][bi] += 1;
            }
        }
    }
    let mut seq = Vec::with_capacity(len);
    for c in &counts {
        let total = c[0] + c[1] + c[2] + c[3];
        let best = (0..4).max_by_key(|j| c[*j]).unwrap_or(0);
        if total == 0 || (c[best] as f64) / (total as f64) < min_majority {
            seq.push(b'N');
        } else {
            seq.push(b"ACGT"[best]);
        }
    }
    seq
}

/// 共识与真参考切片的逐列 Hamming：两列都是可计碱基（`bidx` 有解，即非 N
/// 类歧义码）才计分。indel 在网格上表现为 N 列、双向不计——故该数是分歧的
/// 下界参考而非比对 pident（sub1/sub2 文档口径）。返回 (差异列数, 可比列数)。
fn diff_vs_ref(cons: &[u8], rs: &[u8]) -> (usize, usize) {
    let mut d = 0;
    let mut n = 0;
    for (a, b) in cons.iter().zip(rs.iter()) {
        if bidx(*a).is_some() && bidx(*b).is_some() {
            n += 1;
            if a != b {
                d += 1;
            }
        }
    }
    (d, n)
}

/// 参考同源池的区分列考据：只在“已保留非参考簇一致判为与参考不同”的
/// 体域列上，统计与参考 ≥0.995 一致的 DNA 摆放（hom）覆盖且支持参考碱基
/// 的深度；返回 (参考等位剂量, 有覆盖的区分列数)。只有同源摆放真的覆盖
/// 这些区分列才返回 Some——仅覆盖保守块的同源片段不构成参考等位证据。
#[allow(clippy::too_many_arguments)]
fn ref_allele_evidence(
    ev: &[Ev],
    hom: &[bool],
    kept: &[AllelePart],
    contigs: &ContigRefs<'_>,
    refwin: &[u8],
    bl: i64,
    bh: i64,
    p: &PloidyParams,
    lam_cov: f64,
) -> Option<(f64, usize)> {
    if bl < 0 || bh <= bl {
        return None;
    }
    let b0 = bl as usize;
    let b1 = bh as usize;
    if b1 > refwin.len() {
        return None;
    }
    let rbody = &refwin[b0..b1];
    let body_len = b1 - b0;
    let mut disc = vec![false; body_len];
    let mut any = false;
    for part in kept {
        let cons = part_consensus(part, ev, contigs, bl, bh, p.min_majority);
        if cons.len() != body_len {
            continue;
        }
        for (i, &r) in rbody.iter().enumerate() {
            if bidx(r).is_some() && bidx(cons[i]).is_some() && cons[i] != r {
                disc[i] = true;
                any = true;
            }
        }
    }
    if !any {
        return None;
    }
    let mut covered = vec![false; body_len];
    let mut depth_w = 0.0f64;
    for (i, &is_hom) in hom.iter().enumerate() {
        if !is_hom {
            continue;
        }
        let e = &ev[i];
        let u = contigs.get(e.pl.contig);
        let proj: std::borrow::Cow<'_, [u8]> = if e.pl.flip {
            std::borrow::Cow::Owned(revcomp_seq(&u.seq))
        } else {
            std::borrow::Cow::Borrowed(&u.seq[..])
        };
        let mut supp = 0usize;
        for (j, &b) in proj.iter().enumerate() {
            let pos = e.pl.start + j as i64;
            if pos < bl || pos >= bh {
                continue;
            }
            let idx = (pos - bl) as usize;
            if !disc[idx] {
                continue;
            }
            if bidx(b).is_some() && b == rbody[idx] {
                supp += 1;
                covered[idx] = true;
            }
        }
        if supp > 0 {
            depth_w += u.cov_mean * supp as f64;
        }
    }
    let union_cols = covered.iter().filter(|&&x| x).count();
    if union_cols == 0 {
        return None;
    }
    let dosage = (depth_w / union_cols as f64) / lam_cov.max(1e-9);
    Some((dosage, union_cols))
}

fn capped_round_sum(kept: &[AllelePart], homol_d: f64, d_win: f64, pool_present: bool) -> f64 {
    let mut sum: f64 = kept.iter().map(|pt| pt.dosage.round().max(0.0)).sum();
    if pool_present {
        sum += homol_d.round().max(0.0).min((d_win.round() - sum).max(0.0));
    }
    sum
}

/// region 坐标的 read 逐列计数视图（补洞阶段锚定 reads 的 4×u8/列）。
/// `off` = 窗口坐标 0 对应的 region 局部坐标（基因起点）。
#[derive(Clone, Copy)]
struct ReadColsView<'a> {
    data: &'a [u8],
    off: i64,
}

#[allow(clippy::too_many_arguments)]
fn try_add_ref_part(
    kept: &mut Vec<AllelePart>,
    d_locus_base: f64,
    d_ref: f64,
    n_sites: usize,
    contigs: Vec<usize>,
    consensus: Option<Vec<u8>>,
    lam_cov: f64,
    p: &PloidyParams,
    homol_d: f64,
    d_win: f64,
    pool_present: bool,
) -> bool {
    if !d_ref.is_finite() || d_ref < p.min_dosage {
        return false;
    }
    let new_d = d_locus_base + d_ref;
    if new_d < 0.6 * p.ploidy as f64 || new_d > p.ploidy as f64 + 0.5 {
        return false;
    }
    let mut trial = kept.clone();
    trial.push(AllelePart {
        contigs,
        depth: d_ref * lam_cov,
        dosage: d_ref,
        het_sites: n_sites,
        fragmented: false,
        consensus,
        diff_ref: 0,
        ref_cmp: 0,
    });
    let trial_sum = capped_round_sum(&trial, homol_d, d_win, pool_present);
    if (trial_sum - d_win.round()).abs() >= 2.0 {
        return false;
    }
    trial.sort_by(|a, b| {
        b.dosage
            .partial_cmp(&a.dosage)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.contigs[0].cmp(&b.contigs[0]))
    });
    *kept = trial;
    true
}

/// read-backed 参考等位 fallback：仅单分簇候选。用锚定 reads 在区分列上的
/// 参考碱基（R）与非参考共识碱基（A）支持比估参考等位剂量：
/// `d_ref = d_alt × ΣR/ΣA`，只选双碱基都有明确支持、且两者合计占该列 ≥80%
/// 的干净区分列（过滤固定种间差异列/ indel 噪声）。参考样序列 = 同源 contig
/// 共识在已证实区分列叠回参考碱基（未覆盖列为 N，不臆造）。
#[allow(clippy::too_many_arguments)]
fn read_ref_allele_evidence(
    ev: &[Ev],
    hom_ids: &[usize],
    kept: &AllelePart,
    contigs: &ContigRefs<'_>,
    refwin: &[u8],
    bl: i64,
    bh: i64,
    rc: &ReadColsView<'_>,
    p: &PloidyParams,
) -> Option<(f64, usize, Vec<u8>)> {
    if bl < 0 || bh <= bl {
        return None;
    }
    let body_len = (bh - bl) as usize;
    let b0 = bl as usize;
    let b1 = bh as usize;
    if b1 > refwin.len() || b1 - b0 != body_len {
        return None;
    }
    let rbody = &refwin[b0..b1];
    let alt_cons = part_consensus(kept, ev, contigs, bl, bh, p.min_majority);
    if alt_cons.len() != body_len || rc.data.is_empty() {
        return None;
    }
    let mut sel = vec![false; body_len];
    let mut sum_r = 0u64;
    let mut sum_a = 0u64;
    let mut n_sel = 0usize;
    for idx in 0..body_len {
        let Some(ai) = bidx(alt_cons[idx]) else {
            continue;
        };
        let Some(ri) = bidx(rbody[idx]) else {
            continue;
        };
        if alt_cons[idx] == rbody[idx] {
            continue;
        }
        let pos = rc.off + bl + idx as i64;
        if pos < 0 {
            continue;
        }
        let Some(p4) = (pos as usize).checked_mul(4) else {
            continue;
        };
        if p4 + 4 > rc.data.len() {
            continue;
        }
        let c = [
            rc.data[p4] as u64,
            rc.data[p4 + 1] as u64,
            rc.data[p4 + 2] as u64,
            rc.data[p4 + 3] as u64,
        ];
        let t = c[0] + c[1] + c[2] + c[3];
        let r = c[ri];
        let a = c[ai];
        if t < 4 || r < 2 || a < 2 {
            continue;
        }
        if r * 10 < t || a * 10 < t {
            continue;
        }
        if (r + a) * 10 < t * 8 {
            continue;
        }
        sum_r += r;
        sum_a += a;
        n_sel += 1;
        sel[idx] = true;
    }
    if n_sel < 2 || sum_a == 0 {
        return None;
    }
    let d_ref = kept.dosage * (sum_r as f64) / (sum_a as f64);
    // 参考样共识：同源 contig 共识；已证实的区分列叠回参考碱基。
    let mut ref_seq = if hom_ids.is_empty() {
        vec![b'N'; body_len]
    } else {
        let hom_part = AllelePart {
            contigs: hom_ids.to_vec(),
            depth: 0.0,
            dosage: 0.0,
            het_sites: 0,
            fragmented: false,
            consensus: None,
            diff_ref: 0,
            ref_cmp: 0,
        };
        part_consensus(&hom_part, ev, contigs, bl, bh, p.min_majority)
    };
    if ref_seq.len() != body_len {
        ref_seq = vec![b'N'; body_len];
    }
    for idx in 0..body_len {
        if sel[idx] {
            ref_seq[idx] = rbody[idx];
        } else if ref_seq[idx] == b'N'
            && bidx(alt_cons[idx]).is_some()
            && alt_cons[idx] == rbody[idx]
        {
            ref_seq[idx] = alt_cons[idx];
        }
    }
    Some((d_ref, n_sel, ref_seq))
}

/// 不可判合并（保持旧同序贪心语义）：两组件间零条成功比对 = 无法证明不同
/// → 合并记碎片链。旧实现对每个组件对重扫全部 comparable；这里用原组件
/// 邻接位图 + 合并簇的成员/邻接并集。合并只增加链接、不会让已 linked 的
/// 组件对变回 unlinked，因此扫描游标无需回退；合并顺序、成员排序与
/// fragmented 标志与旧实现逐位一致。
fn merge_unlinked_comps(
    mut comps: Vec<(Vec<usize>, bool)>,
    comparable: &[(usize, usize)],
    n: usize,
) -> Vec<(Vec<usize>, bool)> {
    if comps.len() <= 1 {
        return comps;
    }
    let c0 = comps.len();
    let mut comp_of = vec![usize::MAX; n];
    for (ci, (m, _)) in comps.iter().enumerate() {
        for &i in m {
            comp_of[i] = ci;
        }
    }
    let words = c0.div_ceil(64);
    let mut cur_adj = vec![vec![0u64; words]; c0];
    for &(i, j) in comparable {
        if i >= comp_of.len() || j >= comp_of.len() {
            continue;
        }
        let (ci, cj) = (comp_of[i], comp_of[j]);
        if ci != usize::MAX && cj != usize::MAX && ci != cj {
            cur_adj[ci][cj / 64] |= 1u64 << (cj % 64);
            cur_adj[cj][ci / 64] |= 1u64 << (ci % 64);
        }
    }
    let mut mem = vec![vec![0u64; words]; c0];
    for ci in 0..c0 {
        mem[ci][ci / 64] |= 1u64 << (ci % 64);
    }
    let mut members: Vec<Vec<usize>> = comps.iter().map(|(m, _)| m.clone()).collect();
    let mut frag: Vec<bool> = comps.iter().map(|(_, f)| *f).collect();
    let mut active: Vec<usize> = (0..c0).collect();
    let mut ai = 0usize;
    while ai < active.len() {
        let mut bi = ai + 1;
        while bi < active.len() {
            let sa = active[ai];
            let sb = active[bi];
            let linked = cur_adj[sa]
                .iter()
                .zip(mem[sb].iter())
                .any(|(x, y)| (x & y) != 0);
            if linked {
                bi += 1;
                continue;
            }
            let sb = active.remove(bi);
            let sb_mem = std::mem::take(&mut mem[sb]);
            let sb_adj = std::mem::take(&mut cur_adj[sb]);
            for w in 0..words {
                mem[sa][w] |= sb_mem[w];
                cur_adj[sa][w] |= sb_adj[w];
            }
            let mut gm = std::mem::take(&mut members[sb]);
            members[sa].append(&mut gm);
            members[sa].sort_unstable();
            frag[sa] = true;
            // active.remove(bi) 后同一位置即原下一个组件，bi 不自增。
        }
        ai += 1;
    }
    comps = active
        .into_iter()
        .map(|s| (std::mem::take(&mut members[s]), frag[s]))
        .collect();
    comps
}

/// 单点召回：同源池 → 分簇 → 不可判合并 → 剂量 → 四律判定。
#[allow(clippy::too_many_arguments)]
fn recall_one(
    region: usize,
    ev: &[Ev],
    contigs: &ContigRefs<'_>,
    win: i64,
    refwin: Option<&[u8]>,
    lam_cov: f64,
    p: &PloidyParams,
    read_cols: Option<ReadColsView<'_>>,
    read_links: &[(u32, u32)],
) -> LocusRecall {
    let lam_cov = lam_cov.max(1e-9); // 单拷贝深度（k-mer 覆盖量纲，同 dup_dosage 的 λ）
    let n_direct = ev.iter().filter(|e| !e.purged).count();
    let n_purged = ev.len() - n_direct;
    let (bl, bh) = body_span_win(win, p);
    // 体域无证据的摆放（体交叠 < min_overlap_bp）：只证明侧翼共线性，对剂量、
    // 分簇、铁律 4 全部不可用——先丢弃，防止共线碎片把真等位拖进合并级联。
    let ev: Vec<Ev> = ev
        .iter()
        .filter(|e| bclip(&e.pl, bl, bh) >= ev_min_overlap(e.pl.len, p) as f64)
        .cloned()
        .collect();
    // 窗口读数 D：铁律 4 交叉验证与无分簇位点的兜底读数。分母取证据**实际
    // 覆盖**的体域列并集而非全体域——等位臂只盖分歧块时按全窗折算会把 4 份
    // 读成 1 份、铁律 4 全线假阳性（夹具实测第四课）。多等位共列时积分天然
    // 求和（各等位的 kmer 深度都真实落在同一列），读数 = 列均深 ÷ 单拷贝深。
    let dose_ev: Vec<&Ev> = ev.iter().filter(|e| is_dose_ev(e)).collect();
    let total_depth: f64 = dose_ev
        .iter()
        .map(|e| contigs.get(e.pl.contig).cov_mean * bclip(&e.pl, bl, bh))
        .sum();
    let mut ivs: Vec<(i64, i64)> = dose_ev
        .iter()
        .map(|e| (e.pl.start.max(bl), (e.pl.start + e.pl.len as i64).min(bh)))
        .filter(|(a, b)| b > a)
        .collect();
    ivs.sort_unstable();
    let mut cov_bp: i64 = 0;
    let mut cur: Option<(i64, i64)> = None;
    for iv in ivs {
        match cur {
            Some((a, b)) if iv.0 <= b => cur = Some((a, b.max(iv.1))),
            _ => {
                if let Some((a, b)) = cur {
                    cov_bp += b - a;
                }
                cur = Some(iv);
            }
        }
    }
    if let Some((a, b)) = cur {
        cov_bp += b - a;
    }
    let d_win = if cov_bp > 0 {
        (total_depth / cov_bp as f64) / lam_cov
    } else {
        0.0
    };
    // ---- 同源池：体域内 ≥60bp 与真参考一致 ≥0.995 → 纯合内容，不入分簇 ----
    let hom: Vec<bool> = if let Some(rw) = refwin {
        ev.iter()
            .map(|e| is_dna_ev(e) && homologous(contigs.get(e.pl.contig), &e.pl, rw, bl, bh, p))
            .collect()
    } else {
        vec![false; ev.len()]
    };
    let mut hom_w = 0.0f64;
    let mut hom_sum = 0.0f64;
    let mut hom_ids: Vec<usize> = Vec::new();
    for (i, e) in ev.iter().enumerate() {
        if hom[i] {
            let w = bclip(&e.pl, bl, bh);
            hom_sum += contigs.get(e.pl.contig).cov_mean * w;
            hom_w += w;
            hom_ids.push(e.pl.contig);
        }
    }
    hom_ids.sort_unstable();
    hom_ids.dedup();
    let homol_d = if hom_w > 0.0 {
        hom_sum / hom_w / lam_cov
    } else {
        0.0
    };
    let pool_present = hom_w > 0.0;
    let empty = |verdict: Verdict, homol: f64| LocusRecall {
        region,
        verdict,
        n_alleles: 0,
        dosage_total: d_win,
        homol_d: homol,
        parts: Vec::new(),
        n_direct,
        n_purged,
    };

    // ---- 分簇：零错配可比对 → 同簇（同源摆放不参与，见模块文档）----
    let n = ev.len();
    let mut uf: Vec<usize> = (0..n).collect();
    let mut comparable: Vec<(usize, usize)> = Vec::new(); // 成功比对的摆放对
    let mut het_pairs: Vec<(usize, usize, usize)> = Vec::new(); // (i,j,错配数)
    let mut dna_order: Vec<usize> = (0..n)
        .filter(|&i| !hom[i] && is_dna_ev(&ev[i]))
        .collect();
    dna_order.sort_unstable_by_key(|&i| ev[i].pl.start);
    for (oi, &i) in dna_order.iter().enumerate() {
        let ei = ev[i].pl.start + ev[i].pl.len as i64;
        for &j in &dna_order[oi + 1..] {
            // dna_order 按 start 升序；start 已超过 ei+max_shift 时，
            //之后 Placement 即使允许最大 shift 也无足够重叠，可直接 break。
            if ev[j].pl.start > ei + p.max_shift {
                break;
            }
            let (a, b) = (&ev[i].pl, &ev[j].pl);
            let pair_min = pair_min_overlap(a.len, b.len, p);
            let max_ov = (a.start + a.len as i64).min(b.start + b.len as i64 + p.max_shift)
                - a.start.max(b.start - p.max_shift);
            if max_ov < pair_min as i64 {
                continue;
            }
            if let Some((ident, valid, _)) = pair_identity(
                contigs.get(a.contig),
                a,
                contigs.get(b.contig),
                b,
                0.0,
                pair_min,
                p.min_complexity,
                p.max_shift,
            ) {
                comparable.push((i, j));
                let m = (ident * valid as f64).round() as usize;
                let hets = valid.saturating_sub(m);
                if hets == 0 {
                    uf_union(&mut uf, i, j);
                } else {
                    het_pairs.push((i, j, hets));
                }
            }
        }
    }
    for (x, &is_hom) in hom.iter().enumerate() {
        if !is_hom && is_dna_ev(&ev[x]) {
            uf_find(&mut uf, x);
        }
    }

    // ---- 组件（含 fragmented 合并标志）----
    let mut comps: Vec<(Vec<usize>, bool)> = Vec::new(); // (members, fragmented)
    let mut root_to_comp: HashMap<usize, usize> = HashMap::new();
    for (i, &r) in uf.iter().enumerate() {
        if hom[i] || !is_dna_ev(&ev[i]) {
            continue;
        }
        if let Some(&ci) = root_to_comp.get(&r) {
            comps[ci].0.push(i);
        } else {
            root_to_comp.insert(r, comps.len());
            comps.push((vec![i], false));
        }
    }
    for (m, _) in comps.iter_mut() {
        m.sort_unstable();
    }
    comps.sort_by_key(|(m, _)| m[0]);
    // read-backed 分相：先用零错配组件与冲突边做约束并查集；只有与双方已有
    // 组件均不冲突的 read 连锁才允许合并（共享保守块不会把不同等位拉平）。
    if !read_links.is_empty() && comps.len() > 1 {
        let c0 = comps.len();
        let mut comp_of = vec![usize::MAX; n];
        for (ci, (m, _)) in comps.iter().enumerate() {
            for &i in m {
                comp_of[i] = ci;
            }
        }
        let mut adj: Vec<HashSet<usize>> = vec![HashSet::new(); c0];
        for &(i, j, _) in &het_pairs {
            let ci = comp_of[i];
            let cj = comp_of[j];
            if ci != cj && ci != usize::MAX && cj != usize::MAX {
                adj[ci].insert(cj);
                adj[cj].insert(ci);
            }
        }
        let mut cparent: Vec<usize> = (0..c0).collect();
        for &(a, b) in read_links {
            let (a, b) = (a as usize, b as usize);
            if a >= n || b >= n || hom[a] || hom[b] {
                continue;
            }
            let ca = comp_of[a];
            let cb = comp_of[b];
            if ca == usize::MAX || cb == usize::MAX || ca == cb {
                continue;
            }
            let ra = uf_find(&mut cparent, ca);
            let rb = uf_find(&mut cparent, cb);
            if ra == rb {
                continue;
            }
            if adj[ra].contains(&rb) {
                continue;
            }
            let (rk, rg) = if ra < rb { (ra, rb) } else { (rb, ra) };
            cparent[rg] = rk;
            let neigh: Vec<usize> = adj[rg].drain().collect();
            for x in neigh {
                if x == rk {
                    continue;
                }
                let xr = uf_find(&mut cparent, x);
                adj[x].remove(&rg);
                if xr != rk {
                    adj[xr].insert(rk);
                    adj[rk].insert(xr);
                }
            }
            adj[rk].remove(&rk);
        }
        let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
        for (ci, (members, _)) in comps.iter().enumerate() {
            let root = uf_find(&mut cparent, ci);
            match groups.iter_mut().find(|(r, _)| *r == root) {
                Some((_, m)) => m.extend_from_slice(members),
                None => groups.push((root, members.clone())),
            }
        }
        comps = groups
            .into_iter()
            .map(|(_, mut m)| {
                m.sort_unstable();
                (m, false)
            })
            .collect();
        comps.sort_by_key(|(m, _)| m[0]);
    }
    comps = merge_unlinked_comps(comps, &comparable, n);

    // ---- 剂量（拷贝份数口径：簇体域加权平均深度 ÷ 单拷贝深度）+ 跨簇错配计数 ----
    let mut parts: Vec<AllelePart> = Vec::new();
    for (members, fragmented) in &comps {
        let mut psum = 0.0f64;
        let mut wsum = 0.0f64;
        for &i in members {
            let w = bclip(&ev[i].pl, bl, bh);
            psum += contigs.get(ev[i].pl.contig).cov_mean * w;
            wsum += w;
        }
        let het_sites: usize = het_pairs
            .iter()
            .filter(|(i, j, _)| {
                (members.contains(i) && !members.contains(j))
                    || (members.contains(j) && !members.contains(i))
            })
            .map(|(_, _, h)| *h)
            .sum();
        let mut ids: Vec<usize> = members.iter().map(|i| ev[*i].pl.contig).collect();
        ids.sort_unstable();
        ids.dedup();
        // 体交叠为零的摆放不可能在此（<min_overlap_bp 已整体弃证）；兜底记
        // 0 剂量（无体域证据 = 无从谈份数），由门槛自然出局。
        let dosage = if wsum > 0.0 {
            psum / wsum / lam_cov
        } else {
            0.0
        };
        parts.push(AllelePart {
            contigs: ids,
            depth: psum,
            dosage,
            het_sites,
            fragmented: *fragmented,
            consensus: None,
            diff_ref: 0,
            ref_cmp: 0,
        });
    }

    // pan 联合倍性抽取：返回全部非参考簇；同源池只在无任何非参考簇时作为
    // 纯合参考样单簇，或经区分列考据确实覆盖参考碱基时作为独立参考样簇
    // （与默认 ref-allele 同一判据，避免把保守块交集重复计成等位）。剂量已按
    // 外部 λ 标定，不在此做四律裁决；跨画布联合裁决由 panploidy 完成。
    if p.pan_extract {
        let mut all: Vec<AllelePart> = parts
            .into_iter()
            .filter(|pt| pt.dosage >= p.min_dosage)
            .collect();
        if all.is_empty() {
            if hom_w > 0.0 && homol_d >= p.min_dosage {
                let mut ids = hom_ids.clone();
                ids.sort_unstable();
                ids.dedup();
                all.push(AllelePart {
                    contigs: ids,
                    depth: hom_sum,
                    dosage: homol_d,
                    het_sites: 0,
                    fragmented: false,
                    consensus: None,
                    diff_ref: 0,
                    ref_cmp: 0,
                });
            }
        } else if let Some(refw) = refwin {
            if let Some((d_ref, n_disc)) =
                ref_allele_evidence(&ev, &hom, &all, contigs, refw, bl, bh, p, lam_cov)
            {
                if d_ref >= p.min_dosage {
                    let mut ids = hom_ids.clone();
                    ids.sort_unstable();
                    ids.dedup();
                    all.push(AllelePart {
                        contigs: ids,
                        depth: d_ref * lam_cov,
                        dosage: d_ref,
                        het_sites: n_disc,
                        fragmented: false,
                        consensus: None,
                        diff_ref: 0,
                        ref_cmp: 0,
                    });
                }
            }
        }
        all.sort_by(|a, b| {
            b.dosage
                .partial_cmp(&a.dosage)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.contigs.first().cmp(&b.contigs.first()))
        });
        let d_total: f64 = all.iter().map(|pt| pt.dosage).sum();
        let verdict = if all.len() >= 2 {
            Verdict::Recalled
        } else {
            Verdict::Single
        };
        return LocusRecall {
            region,
            verdict,
            n_alleles: all.len(),
            dosage_total: d_total,
            homol_d: 0.0,
            parts: all,
            n_direct,
            n_purged,
        };
    }
    // ---- 铁律 2/3：门槛 + 降序 + 截断 ----
    let mut kept: Vec<AllelePart> = parts
        .into_iter()
        .filter(|pt| pt.dosage >= p.min_dosage)
        .collect();
    kept.sort_by(|a, b| {
        b.dosage
            .partial_cmp(&a.dosage)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.contigs[0].cmp(&b.contigs[0]))
    });

    // 全位点纯合（零鉴别分簇、同源池覆盖全位点）：池即参考等位，单分簇入账。
    let pool_only = kept.is_empty() && pool_present;
    if pool_only {
        kept.push(AllelePart {
            contigs: hom_ids.clone(),
            depth: hom_sum,
            dosage: homol_d,
            het_sites: 0,
            fragmented: false,
            consensus: None,
            diff_ref: 0,
            ref_cmp: 0,
        });
    }
    let d_locus_base = if !kept.is_empty() {
        kept.iter().map(|pt| pt.dosage).sum()
    } else {
        d_win
    };
    // opt-in 参考同源池考据：仅候选将被判 lowdepth（非 pool_only、剂量在
    // [0.25P,0.6P)）且同源摆放覆盖区分列支持参考碱基时，尝试把参考样
    // 等位作为独立簇入账；只有入账后能升级为 recalled 且同时通过铁律 3/4
    // 才接受（不把 lowdepth 改成 ambig，也不虚报）。
    let mut ref_consumed = false;
    let base_law4 =
        (capped_round_sum(&kept, homol_d, d_win, pool_present) - d_win.round()).abs() >= 2.0;
    if p.ref_allele
        && pool_present
        && !pool_only
        && !kept.is_empty()
        && kept.len() < p.ploidy
        && !base_law4
        && d_locus_base >= 0.25 * p.ploidy as f64
        && d_locus_base < 0.6 * p.ploidy as f64
    {
        if let Some(refw) = refwin {
            let mut added = false;
            if let Some((d_ref, n_disc)) =
                ref_allele_evidence(&ev, &hom, &kept, contigs, refw, bl, bh, p, lam_cov)
            {
                added = try_add_ref_part(
                    &mut kept,
                    d_locus_base,
                    d_ref,
                    n_disc,
                    hom_ids.clone(),
                    None,
                    lam_cov,
                    p,
                    homol_d,
                    d_win,
                    pool_present,
                );
            }
            if !added && p.read_ref && kept.len() == 1 {
                if let Some(rc) = read_cols {
                    if let Some((d_ref, n_sel, cons)) = read_ref_allele_evidence(
                        &ev, &hom_ids, &kept[0], contigs, refw, bl, bh, &rc, p,
                    ) {
                        let contigs_use = if hom_ids.is_empty() {
                            kept[0].contigs.clone()
                        } else {
                            hom_ids.clone()
                        };
                        added = try_add_ref_part(
                            &mut kept,
                            d_locus_base,
                            d_ref,
                            n_sel,
                            contigs_use,
                            Some(cons),
                            lam_cov,
                            p,
                            homol_d,
                            d_win,
                            pool_present,
                        );
                    }
                }
            }
            if added {
                ref_consumed = true;
            }
        }
    }
    let d_locus = if !kept.is_empty() {
        kept.iter().map(|pt| pt.dosage).sum()
    } else {
        d_win
    };
    let col_hom = if pool_only || ref_consumed {
        0.0
    } else {
        homol_d
    };
    if d_locus < 0.25 * p.ploidy as f64 {
        return empty(Verdict::Absence, homol_d); // 深度不足声明的四分之一：判缺失
    }
    if d_locus > p.ploidy as f64 + 0.5 {
        return empty(Verdict::Ambig, homol_d); // 铁律 3 上界：读数超声明倍性
    }

    // ---- 判定（铁律 4 用截断前的完整证据集评，截断是呈现层的事）----
    // 自洽核对的池入账（夹具实测第五课）：池（纯合列）可能全是分簇拷贝的
    // 交集（L1：分簇读数已饱和 D，池一份都不另计），也可能含独立参考等位
    // （L4：分簇读数低于 D 的部分由池补足）。列与拷贝的映射在 kmer 层面
    // 不可判，取保守形式：池最多补到 D 的缺口，超出即交集、不足即疑缺。
    let sum_round = capped_round_sum(&kept, homol_d, d_win, pool_present);
    let law4 = !pool_only && (sum_round - d_win.round()).abs() >= 2.0;
    let mut verdict = if law4 {
        Verdict::Ambig
    } else if kept.len() >= 2 {
        Verdict::Recalled
    } else {
        match kept.first() {
            Some(pt) if pt.dosage > 1.5 => Verdict::Collapsed,
            _ => Verdict::Single,
        }
    };
    // 缺份方向如实降级（绝不虚报方向不受影响；单拷贝在 P≥4 声明下即缺份）。
    if matches!(
        verdict,
        Verdict::Recalled | Verdict::Collapsed | Verdict::Single
    ) && d_locus < 0.6 * p.ploidy as f64
    {
        verdict = Verdict::LowDepth;
    }
    if verdict == Verdict::Ambig {
        return empty(Verdict::Ambig, homol_d);
    }
    kept.truncate(p.ploidy);
    let n_alleles = kept.len();
    LocusRecall {
        region,
        verdict,
        n_alleles,
        dosage_total: d_locus,
        homol_d: col_hom,
        parts: kept,
        n_direct,
        n_purged,
    }
}

/// Writer 侧 locus 元数据：标签 + 已展平的 seqid/坐标（区域级与基因级共用）。
#[derive(Debug, Clone)]
pub struct LocusMeta {
    pub label: String,
    pub seqid: String,
    pub start: i64,
    pub end: i64,
}

/// 区域级 meta：label=`locus{i+1}`、seqid 取参考名（缺省 `seq{idx}`）。
pub fn locus_metas_from_regions(
    seqid_names: &[String],
    regions: &[TargetRegion],
) -> Vec<LocusMeta> {
    regions
        .iter()
        .enumerate()
        .map(|(i, r)| LocusMeta {
            label: format!("locus{}", i + 1),
            seqid: seqid_names
                .get(r.def.seqid_idx)
                .cloned()
                .unwrap_or_else(|| format!("seq{}", r.def.seqid_idx)),
            start: r.def.start,
            end: r.def.end,
        })
        .collect()
}

/// 基因级 meta：label=基因名（同一画布重名按 manifest 制式追加 `_2`/`_3`）。
pub fn locus_metas_from_genes(seqid_names: &[String], genes: &[GeneLocusMeta]) -> Vec<LocusMeta> {
    let mut seen: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    genes
        .iter()
        .map(|g| {
            let n = seen.entry(g.gene.clone()).or_insert(0);
            *n += 1;
            let label = if *n == 1 {
                g.gene.clone()
            } else {
                format!("{}_{}", g.gene, *n)
            };
            LocusMeta {
                label,
                seqid: seqid_names
                    .get(g.seqid_idx)
                    .cloned()
                    .unwrap_or_else(|| format!("seq{}", g.seqid_idx)),
                start: g.start,
                end: g.end,
            }
        })
        .collect()
}

/// `out.ploidy.tsv`（契约 `#ploidy v1`）meta 版。返回 (行数, recalled 行数)。
pub fn write_ploidy_tsv_meta(
    path: &Path,
    metas: &[LocusMeta],
    recalls: &[LocusRecall],
    p: &PloidyParams,
) -> Result<(usize, usize), CommonError> {
    let f = crate::phase::create_with_parent(path)?;
    let mut w = std::io::BufWriter::new(f);
    writeln!(w, "#ploidy v1")?;
    writeln!(
        w,
        "#columns\tregion\tseqid\tstart\tend\tploidy\tn_alleles\tdosage_total\tverdict\thet_sites\talleles\tevidence\tfragmented\thomol"
    )?;
    let mut n_recalled = 0usize;
    for rec in recalls {
        let m = &metas[rec.region];
        let alleles = rec
            .parts
            .iter()
            .enumerate()
            .map(|(i, pt)| format!("A{}:d{:.2}", i + 1, pt.dosage))
            .collect::<Vec<_>>()
            .join(";");
        let het: usize = rec.parts.iter().map(|pt| pt.het_sites).sum();
        let frag = rec.parts.iter().any(|pt| pt.fragmented);
        n_recalled += (rec.verdict == Verdict::Recalled) as usize;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\tdirect:{}/purged:{}\t{}\t{}",
            m.label,
            m.seqid,
            m.start,
            m.end,
            p.ploidy,
            rec.n_alleles,
            rec.dosage_total,
            rec.verdict.as_str(),
            het,
            if alleles.is_empty() { "-" } else { &alleles },
            rec.n_direct,
            rec.n_purged,
            u8::from(frag),
            if rec.homol_d > 0.0 {
                format!("{:.2}", rec.homol_d)
            } else {
                "-".to_string()
            },
        )?;
    }
    w.flush()?;
    Ok((recalls.len(), n_recalled))
}

/// `out.ploidy.tsv` 区域级入口（旧签名，产物逐字节不变）。
pub fn write_ploidy_tsv(
    path: &Path,
    seqid_names: &[String],
    regions: &[TargetRegion],
    recalls: &[LocusRecall],
    p: &PloidyParams,
) -> Result<(usize, usize), CommonError> {
    let metas = locus_metas_from_regions(seqid_names, regions);
    write_ploidy_tsv_meta(path, &metas, recalls, p)
}

/// `out.ploidy.tsv` 基因级入口：行名/坐标为基因名与基因区间。
pub fn write_ploidy_tsv_genes(
    path: &Path,
    seqid_names: &[String],
    genes: &[GeneLocusMeta],
    recalls: &[LocusRecall],
    p: &PloidyParams,
) -> Result<(usize, usize), CommonError> {
    let metas = locus_metas_from_genes(seqid_names, genes);
    write_ploidy_tsv_meta(path, &metas, recalls, p)
}

/// 单画布等位 fasta 出集：(画布 tag, seqid 名, regions, 召回表)。tag 为空即
/// 单参考布局（记录名 `locusN_Ai`，与 pan 前缀制式逐字节兼容）。
pub type PloidyCanvas<'a> = (&'a str, &'a [String], &'a [TargetRegion], &'a [LocusRecall]);

/// 泛化版画布元组（区域级 / 基因级共用）：(画布 tag, locus metas, 召回表)。
pub type LocusCanvas<'a> = (&'a str, &'a [LocusMeta], &'a [LocusRecall]);

/// 基因级画布元组：(画布 tag, seqid 名, 基因元数据, 召回表)。
pub type GenePloidyCanvas<'a> = (
    &'a str,
    &'a [String],
    &'a [GeneLocusMeta],
    &'a [LocusRecall],
);

/// `out.ploidy_alleles.fa`：仅 `recalled` 位点的分簇共识逐条写出
/// （collapse/single 不出序列——铁律 1 的产物面兑现）。返回条数。
pub fn write_ploidy_alleles_multi_meta(
    path: &Path,
    canvases: &[LocusCanvas<'_>],
) -> Result<usize, CommonError> {
    let f = crate::phase::create_with_parent(path)?;
    let mut w = std::io::BufWriter::new(f);
    let mut n = 0usize;
    for &(tag, metas, recalls) in canvases {
        let prefix = if tag.is_empty() {
            String::new()
        } else {
            format!("{tag}_")
        };
        for rec in recalls {
            if rec.verdict != Verdict::Recalled {
                continue;
            }
            let m = &metas[rec.region];
            for (i, pt) in rec.parts.iter().enumerate() {
                let Some(cs) = &pt.consensus else { continue };
                writeln!(
                    w,
                    ">{}{}_A{} seqid={} dosage={:.2} het={} fragmented={} contigs={}",
                    prefix,
                    m.label,
                    i + 1,
                    m.seqid,
                    pt.dosage,
                    pt.het_sites,
                    u8::from(pt.fragmented),
                    pt.contigs.len(),
                )?;
                for chunk in cs.chunks(60) {
                    w.write_all(chunk)?;
                    w.write_all(b"\n")?;
                }
                n += 1;
            }
        }
    }
    w.flush()?;
    Ok(n)
}

/// `out.ploidy_alleles.fa`：仅 `recalled` 位点的分簇共识逐条写出
/// （collapse/single 不出序列——铁律 1 的产物面兑现）。返回条数。
/// 单参考入口 = multi 的空 tag 特例：产物与 pan 版逐字节兼容。
pub fn write_ploidy_alleles(
    path: &Path,
    seqid_names: &[String],
    regions: &[TargetRegion],
    recalls: &[LocusRecall],
) -> Result<usize, CommonError> {
    write_ploidy_alleles_multi(path, &[("", seqid_names, regions, recalls)])
}

/// pan 多画布版：全画布共写一个 fasta，记录名前缀画布 tag（`{sp}_locusN_Ai`）
/// 避免跨画布撞名；坐标/seqid 各自照旧（画布只当坐标锚，铁律语义逐画布独立）。
/// 返回条数。
pub fn write_ploidy_alleles_multi(
    path: &Path,
    canvases: &[PloidyCanvas<'_>],
) -> Result<usize, CommonError> {
    let metas_per: Vec<Vec<LocusMeta>> = canvases
        .iter()
        .map(|(_, names, regions, _)| locus_metas_from_regions(names, regions))
        .collect();
    let lc: Vec<LocusCanvas<'_>> = canvases
        .iter()
        .zip(metas_per.iter())
        .map(|((tag, _, _, recalls), metas)| (*tag, metas.as_slice(), *recalls))
        .collect();
    write_ploidy_alleles_multi_meta(path, &lc)
}

/// 基因级单画布等位 fasta（记录名 `{gene}_Ai`）。
pub fn write_ploidy_alleles_genes(
    path: &Path,
    seqid_names: &[String],
    genes: &[GeneLocusMeta],
    recalls: &[LocusRecall],
) -> Result<usize, CommonError> {
    write_ploidy_alleles_multi_genes(path, &[("", seqid_names, genes, recalls)])
}

/// 基因级 pan 等位 fasta（记录名 `{sp}_{gene}_Ai`）。
pub fn write_ploidy_alleles_multi_genes(
    path: &Path,
    canvases: &[GenePloidyCanvas<'_>],
) -> Result<usize, CommonError> {
    let metas_per: Vec<Vec<LocusMeta>> = canvases
        .iter()
        .map(|(_, names, genes, _)| locus_metas_from_genes(names, genes))
        .collect();
    let lc: Vec<LocusCanvas<'_>> = canvases
        .iter()
        .zip(metas_per.iter())
        .map(|((tag, _, _, recalls), metas)| (*tag, metas.as_slice(), *recalls))
        .collect();
    write_ploidy_alleles_multi_meta(path, &lc)
}

// ================= G7：代表视图（默认输出；--ploidy-all 全量） =================

/// 从位点共识中挑差距最大的分簇对：可比列逐列 Hamming（两列皆非 N 才判，
/// N 列双向不计分）。并列取 (i, j) 升序先见者，确定性。返回 (i, j, 差异列数)；
/// 有序列的分簇不足 2 个返回 None。
pub fn top2_pair(parts: &[AllelePart]) -> Option<(usize, usize, usize)> {
    let cons: Vec<(usize, &[u8])> = parts
        .iter()
        .enumerate()
        .filter_map(|(i, pt)| pt.consensus.as_deref().map(|c| (i, c)))
        .collect();
    let mut best: Option<(usize, usize, usize)> = None;
    for (xi, (i, a)) in cons.iter().enumerate() {
        for (j, b) in &cons[xi + 1..] {
            let diff = a
                .iter()
                .zip(b.iter())
                .filter(|(x, y)| **x != b'N' && **y != b'N' && *x != *y)
                .count();
            if best.is_none_or(|(_, _, d)| diff > d) {
                best = Some((*i, *j, diff));
            }
        }
    }
    best
}

/// sub1/sub2 排序：更近参考者为 sub1。两侧都要 `ref_cmp>0` 才构成有效比较；
/// 距离相等或任一侧无从计参考一律判打平（tie=1），此时 sub1 = 原 A 序号小者
/// ——确定性来自序号，不假装距离能定方向。返回 (sub1_idx, sub2_idx, tie)。
pub fn order_sub(i: usize, j: usize, pi: &AllelePart, pj: &AllelePart) -> (usize, usize, u8) {
    if pi.ref_cmp > 0 && pj.ref_cmp > 0 && pi.diff_ref != pj.diff_ref {
        if pi.diff_ref < pj.diff_ref {
            (i, j, 0)
        } else {
            (j, i, 0)
        }
    } else {
        (i, j, 1)
    }
}

/// `out.ploidy_top2.tsv` + `out.sub1.fa` + `out.sub2.fa`（契约
/// `#ploidy-top2 v1`）meta 版。返回 (表行数, 双序列对数, 打平对数)。
pub fn write_ploidy_top2_multi_meta(
    path_tsv: &Path,
    path_sub1: &Path,
    path_sub2: &Path,
    canvases: &[LocusCanvas<'_>],
) -> Result<(usize, usize, usize), CommonError> {
    let f = crate::phase::create_with_parent(path_tsv)?;
    let mut w = std::io::BufWriter::new(f);
    let f1 = crate::phase::create_with_parent(path_sub1)?;
    let mut w1 = std::io::BufWriter::new(f1);
    let f2 = crate::phase::create_with_parent(path_sub2)?;
    let mut w2 = std::io::BufWriter::new(f2);
    writeln!(w, "#ploidy-top2 v1")?;
    writeln!(
        w,
        "#columns\tcanvas\tregion\tseqid\tstart\tend\tverdict\tn_alleles\tpick\tsub1\tdosage_1\tsub2\tdosage_2\tdiff_sites\tdiff_ref_1\tdiff_ref_2\tsub_tie\tfragmented"
    )?;
    let head = "#sub v1 sub1/sub2 = 按位点以到参考的逐列距离定向（sub1=近参考侧，\
距离是下界参考非 pident）；sub_tie 位点为序号武断定向。这是局部标签、非全基因组\
分相的亚基因组——准确归属请用本 fasta 对建多物种单基因树";
    writeln!(w1, "{}", head)?;
    writeln!(w2, "{}", head)?;
    let mut nrow = 0usize;
    let mut npair = 0usize;
    let mut ntie = 0usize;
    for &(tag, metas, recalls) in canvases {
        let canvas = if tag.is_empty() { "-" } else { tag };
        let prefix = if tag.is_empty() {
            String::new()
        } else {
            format!("{tag}_")
        };
        for rec in recalls {
            if !matches!(
                rec.verdict,
                Verdict::Recalled | Verdict::Collapsed | Verdict::Single
            ) {
                continue;
            }
            let m = &metas[rec.region];
            let frag = u8::from(rec.parts.iter().any(|pt| pt.fragmented));
            let (pick, s_ix, s_d, t_ix, t_d, diff, dref_s, dref_t, tie) = match top2_pair(
                &rec.parts,
            ) {
                Some((i, j, d)) if rec.verdict == Verdict::Recalled => {
                    npair += 1;
                    let (si, tj, tie) = order_sub(i, j, &rec.parts[i], &rec.parts[j]);
                    ntie += usize::from(tie == 1);
                    for (k, other, wf, subn) in [(si, tj, &mut w1, 1u8), (tj, si, &mut w2, 2)] {
                        let pt = &rec.parts[k];
                        let dr = if pt.ref_cmp > 0 {
                            format!("{}", pt.diff_ref)
                        } else {
                            "NA".to_string()
                        };
                        writeln!(
                                wf,
                                ">{}{}_A{} seqid={} dosage={:.2} diff_sites={} diff_ref={} n_alleles={} sub={} pair_with=A{}",
                                prefix,
                                m.label,
                                k + 1,
                                m.seqid,
                                pt.dosage,
                                d,
                                dr,
                                rec.n_alleles,
                                subn,
                                other + 1,
                            )?;
                        for chunk in pt.consensus.as_deref().unwrap_or(&[]).chunks(60) {
                            wf.write_all(chunk)?;
                            wf.write_all(b"\n")?;
                        }
                    }
                    (
                        "pair",
                        format!("A{}", si + 1),
                        format!("{:.2}", rec.parts[si].dosage),
                        format!("A{}", tj + 1),
                        format!("{:.2}", rec.parts[tj].dosage),
                        d.to_string(),
                        if rec.parts[si].ref_cmp > 0 {
                            format!("{}", rec.parts[si].diff_ref)
                        } else {
                            "-".to_string()
                        },
                        if rec.parts[tj].ref_cmp > 0 {
                            format!("{}", rec.parts[tj].diff_ref)
                        } else {
                            "-".to_string()
                        },
                        tie.to_string(),
                    )
                }
                _ => (
                    "single",
                    "A1".to_string(),
                    format!("{:.2}", rec.parts.first().map_or(0.0, |pt| pt.dosage)),
                    "-".to_string(),
                    "-".to_string(),
                    "-".to_string(),
                    "-".to_string(),
                    "-".to_string(),
                    "-".to_string(),
                ),
            };
            nrow += 1;
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                canvas,
                m.label,
                m.seqid,
                m.start,
                m.end,
                rec.verdict.as_str(),
                rec.n_alleles,
                pick,
                s_ix,
                s_d,
                t_ix,
                t_d,
                diff,
                dref_s,
                dref_t,
                tie,
                frag,
            )?;
        }
    }
    w.flush()?;
    w1.flush()?;
    w2.flush()?;
    Ok((nrow, npair, ntie))
}

/// `out.ploidy_top2.tsv` + `out.sub1.fa` + `out.sub2.fa`（契约
/// `#ploidy-top2 v1`）：多倍体召回的代表视图——每位点至多两条序列。Recalled
/// 位点取跨列差异最大的一对，再按到真参考的逐列距离定向：近侧进 sub1、远侧
/// 进 sub2（`order_sub`；距离只是下界参考，打平位点 `sub_tie=1` 按 A 序号
/// 定向）。**sub1/sub2 是按位点的局部标签，不是全基因组分相的亚基因组**——
/// 准确归属要用这两个 fasta 去建多物种单基因树（文件头注释同话）。
/// Collapsed/Single 一行一条不进 fasta（铁律 1）；LowDepth/Absence/Ambig
/// 不进表。ploidy.tsv / ploidy_alleles.fa 全集不受影响。
/// 返回 (表行数, 双序列对数, 打平对数)。
pub fn write_ploidy_top2_multi(
    path_tsv: &Path,
    path_sub1: &Path,
    path_sub2: &Path,
    canvases: &[PloidyCanvas<'_>],
) -> Result<(usize, usize, usize), CommonError> {
    let metas_per: Vec<Vec<LocusMeta>> = canvases
        .iter()
        .map(|(_, names, regions, _)| locus_metas_from_regions(names, regions))
        .collect();
    let lc: Vec<LocusCanvas<'_>> = canvases
        .iter()
        .zip(metas_per.iter())
        .map(|((tag, _, _, recalls), metas)| (*tag, metas.as_slice(), *recalls))
        .collect();
    write_ploidy_top2_multi_meta(path_tsv, path_sub1, path_sub2, &lc)
}

/// 单画布入口（空 tag，即 [`write_ploidy_top2_multi`] 的单参考特例）。
pub fn write_ploidy_top2(
    path_tsv: &Path,
    path_sub1: &Path,
    path_sub2: &Path,
    seqid_names: &[String],
    regions: &[TargetRegion],
    recalls: &[LocusRecall],
) -> Result<(usize, usize, usize), CommonError> {
    write_ploidy_top2_multi(
        path_tsv,
        path_sub1,
        path_sub2,
        &[("", seqid_names, regions, recalls)],
    )
}

/// 基因级 `ploidy_top2.tsv` + `sub1.fa`/`sub2.fa`（记录名 `{gene}_Ai`）。
pub fn write_ploidy_top2_genes(
    path_tsv: &Path,
    path_sub1: &Path,
    path_sub2: &Path,
    seqid_names: &[String],
    genes: &[GeneLocusMeta],
    recalls: &[LocusRecall],
) -> Result<(usize, usize, usize), CommonError> {
    write_ploidy_top2_multi_genes(
        path_tsv,
        path_sub1,
        path_sub2,
        &[("", seqid_names, genes, recalls)],
    )
}

/// 基因级 pan top2/sub（记录名 `{sp}_{gene}_Ai`，row region=基因名）。
pub fn write_ploidy_top2_multi_genes(
    path_tsv: &Path,
    path_sub1: &Path,
    path_sub2: &Path,
    canvases: &[GenePloidyCanvas<'_>],
) -> Result<(usize, usize, usize), CommonError> {
    let metas_per: Vec<Vec<LocusMeta>> = canvases
        .iter()
        .map(|(_, names, genes, _)| locus_metas_from_genes(names, genes))
        .collect();
    let lc: Vec<LocusCanvas<'_>> = canvases
        .iter()
        .zip(metas_per.iter())
        .map(|((tag, _, _, recalls), metas)| (*tag, metas.as_slice(), *recalls))
        .collect();
    write_ploidy_top2_multi_meta(path_tsv, path_sub1, path_sub2, &lc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::allele::{PurgeClass, PurgedPlacement};
    use crate::target::{Gene, RegionDef};

    fn unitig(seq: &[u8], cov: f64) -> Unitig {
        Unitig {
            seq: seq.to_vec(),
            cov_min: cov as u16,
            cov_mean: cov,
            cov_max: cov as u16,
            n_kmers: seq.len().saturating_sub(24),
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    fn pl(contig: usize, start: i64, len: usize) -> TargetPlacement {
        TargetPlacement {
            qstart: 0,
            contig,
            start,
            len,
            flip: false,
            anchors: 20,
            source: PlacementSource::Dna,
        }
    }

    fn region(start: i64, end: i64, placements: Vec<TargetPlacement>) -> TargetRegion {
        TargetRegion {
            def: RegionDef {
                seqid_idx: 0,
                start,
                end,
                genes: Vec::new(),
            },
            seq: Vec::new(),
            depth_sum: 0,
            covered: 0,
            placements,
        }
    }

    fn region_with_seq(
        start: i64,
        end: i64,
        placements: Vec<TargetPlacement>,
        seq: Vec<u8>,
    ) -> TargetRegion {
        let mut r = region(start, end, placements);
        r.seq = seq;
        r
    }

    /// 确定性 xorshift 伪随机"编码风"序列（保证 8-mer 复杂度过门）。
    fn seq_of(seed: u64, len: usize) -> Vec<u8> {
        const A: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut x = seed | 1;
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                A[(x % 4) as usize]
            })
            .collect()
    }

    /// 在指定位置换碱基（错配位点 = 等位差异）。
    fn mutate(s: &[u8], pos: &[usize]) -> Vec<u8> {
        let mut v = s.to_vec();
        for &p in pos {
            v[p] = match v[p] {
                b'A' => b'C',
                b'C' => b'A',
                b'G' => b'T',
                _ => b'G',
            };
        }
        v
    }

    fn params(ploidy: usize) -> PloidyParams {
        PloidyParams {
            ploidy,
            ..PloidyParams::default()
        }
    }

    /// 单点召回测试桥：注入固定 λ_cov（单拷贝列均深，k-mer 覆盖量纲）。
    fn one(contigs: &[Unitig], reg: TargetRegion, lam_cov: f64, p: &PloidyParams) -> LocusRecall {
        one_rc(contigs, reg, lam_cov, p, None)
    }

    fn one_rc(
        contigs: &[Unitig],
        mut reg: TargetRegion,
        lam_cov: f64,
        p: &PloidyParams,
        rc: Option<ReadColsView<'_>>,
    ) -> LocusRecall {
        reg.placements
            .sort_by_key(|x| (x.start, std::cmp::Reverse(x.len), x.contig));
        let ev: Vec<Ev> = reg
            .placements
            .iter()
            .map(|x| Ev {
                pl: x.clone(),
                purged: false,
                pidx: 0,
            })
            .collect();
        let crefs = ContigRefs::new(contigs, &[]);
        recall_one(
            0,
            &ev,
            &crefs,
            reg.def.end - reg.def.start,
            (!reg.seq.is_empty()).then_some(reg.seq.as_slice()),
            lam_cov,
            p,
            rc,
            &[],
        )
    }

    #[test]
    fn homologous_flank_does_not_collapse_alleles() {
        // 夹具实测第一课：共线侧翼/纯合主体（同源）若进分簇级联，两真等位必被
        // "不可判→合并"塌成 collapsed×k。v2：同源摆放入池不入簇 → 位点如实 recalled×2。
        // λ_cov=1.0，体域=全窗（shrink 0）。
        let refseq = seq_of(7, 300);
        let a = mutate(&refseq, &[50, 80, 110]);
        let b = mutate(&refseq, &[60, 90, 120]);
        // 块外共线两条（[0,80)、[220,300) 各 80bp）= 同源内容（2 份）；
        // 块内两条等位摆放（各 1 份）。
        let mut r = region(
            0,
            300,
            vec![pl(0, 0, 80), pl(3, 220, 80), pl(1, 80, 140), pl(2, 80, 140)],
        );
        r.seq = refseq.clone();
        let c = [
            unitig(&refseq[..80], 2.0),
            unitig(&a[80..220], 1.0),
            unitig(&b[80..220], 1.0),
            unitig(&refseq[220..], 2.0),
        ];
        let rec = one(&c, r, 1.0, &params(4));
        // λ_cov=1.0：等位剂量 = 列均深 1.0 ÷ 1.0 = 每簇 1 份。
        assert_eq!(rec.verdict, Verdict::LowDepth, "{:?}", rec.verdict);
        // 2 份等位各 1 拷贝 = 2/4 → 缺份降 lowdepth；两分簇独立保持（绝不因共线
        // 内容被级联合并成 collapsed×4 谎报）；共线内容如实记 homol=2.00。
        assert_eq!(rec.n_alleles, 2, "{:?}", rec.parts);
        assert!(
            rec.parts.iter().all(|pt| (pt.dosage - 1.0).abs() < 1e-6),
            "{:?}",
            rec.parts
        );
        assert!(
            !rec.parts.iter().any(|pt| pt.fragmented),
            "等位不得被级联拖并"
        );
        assert!((rec.homol_d - 2.0).abs() < 1e-6, "{:.3}", rec.homol_d);
    }

    #[test]
    fn homologous_pool_reported_but_never_counted_as_allele() {
        // 同源（== 参考）摆放只进 homol 列：n_alleles 不含它（它可能是交集，
        // 铁律 1 禁止把它冒充成独立拷贝）。
        let refseq = seq_of(9, 300);
        let alt = mutate(&refseq, &[50, 120, 260]);
        let r = region_with_seq(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)], refseq.clone());
        let c = [unitig(&refseq, 1.0), unitig(&alt, 2.0)];
        let rec = one(&c, r, 1.0, &params(4));
        // alt 2 份 vs 同源 1 份：分簇读数 Σ=2，窗口读数 D=(1×300+2×300)/300=3，
        // |2−3|=1 不触发铁律 4；2 < 0.6×4 → lowdepth，池如实 1.00 入账。
        assert_eq!(rec.verdict, Verdict::LowDepth);
        assert_eq!(rec.n_alleles, 1, "{:?}", rec.parts);
        assert!((rec.homol_d - 1.0).abs() < 1e-6, "{:.3}", rec.homol_d);
    }

    #[test]
    fn homologous_only_locus_collapses_honestly() {
        // 全位点纯合 4 份（参考即等位）：零鉴别证据 → collapsed×4，序列不外发。
        let refseq = seq_of(11, 300);
        let r = region_with_seq(0, 300, vec![pl(0, 0, 300)], refseq.clone());
        let c = [unitig(&refseq, 4.0)];
        let rec = one(&c, r, 1.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Collapsed);
        assert_eq!(rec.n_alleles, 1);
        assert!(
            (rec.dosage_total - 4.0).abs() < 1e-6,
            "{:.3}",
            rec.dosage_total
        );
        assert_eq!(rec.homol_d, 0.0, "池被消费为唯一分簇时 homol 列置空不双计");
    }

    #[test]
    fn body_shrink_excludes_flank_coverage_from_dosage() {
        // 夹具实测第二课：flank 共线区 4 份全深度不得计入位点剂量。
        // 体域 = [1000,2000)（shrink 1000，窗 3000），侧翼两条同源摆放 cov 4.0 各占 1000bp。
        let refseq = seq_of(13, 3000);
        // 20 个错配（ident 0.98 < 0.995）→ 真等位不是同源内容。
        let body_alt = mutate(
            &refseq[1000..2000],
            &[
                50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850,
                900, 950, 990,
            ],
        );
        let mut r = region(
            0,
            3000,
            vec![
                pl(0, 0, 1000),    // 左 flank（同源）
                pl(1, 2000, 1000), // 右 flank（同源）
                pl(2, 1000, 1000), // 体域 alt 单拷贝
            ],
        );
        r.seq = refseq.clone();
        let c = [
            unitig(&refseq[..1000], 16.0),
            unitig(&refseq[2000..], 16.0),
            unitig(&body_alt, 4.0),
        ];
        let rec = one(
            &c,
            r,
            4.0, // λ_cov = 单拷贝列均深（4.0 cov）
            &PloidyParams {
                ploidy: 4,
                body_shrink: 1000,
                ..Default::default()
            },
        );
        // flank 两份 4.0 cov 若入池/入剂量：d_win≈12 → absence 界以上一片繁荣假象。
        // v2：体域交叠为 0 → 证据丢弃；体域唯一读数 = alt 1 份 → lowdepth（缺 3 份如实）。
        assert_eq!(rec.verdict, Verdict::LowDepth, "{:?}", rec.verdict);
        assert!(
            (rec.dosage_total - 1.0).abs() < 1e-6,
            "{:.3}",
            rec.dosage_total
        );
        assert_eq!(rec.homol_d, 0.0);
    }

    #[test]
    fn recalled_two_equal_alleles() {
        // P=4 双等位 2:2（cov 2.0 各 = 每簇 2 份，λ_cov=1.0）。
        let base = seq_of(7, 300);
        let alt = mutate(&base, &[50, 120, 260]);
        let c = [unitig(&base, 2.0), unitig(&alt, 2.0)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)]),
            1.0,
            &params(4),
        );
        assert_eq!(rec.verdict, Verdict::Recalled);
        assert_eq!(rec.n_alleles, 2);
        assert!(rec.parts.iter().all(|pt| pt.het_sites == 3));
        assert!((rec.dosage_total - 4.0).abs() < 0.01);
    }

    #[test]
    fn identical_copies_collapse_not_duplicated() {
        // 铁律 1：纯合位点 = 一条覆盖 P 份的 contig（cov 4.0，单摆放）。
        let base = seq_of(11, 300);
        let c = [unitig(&base, 4.0)];
        let rec = one(&c, region(0, 300, vec![pl(0, 0, 300)]), 1.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Collapsed);
        assert_eq!(rec.n_alleles, 1);
        assert!((rec.parts[0].dosage - 4.0).abs() < 0.01);
    }

    #[test]
    fn subthreshold_partition_rejected() {
        // 铁律 2：0.4 份噪声簇不独立入账（λ_cov=0.5）。
        let base = seq_of(13, 300);
        let noise_pos: Vec<usize> = (10..70).collect();
        let noise = mutate(&base, &noise_pos);
        let c = [unitig(&base, 1.8), unitig(&noise, 0.2)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)]),
            0.5,
            &params(4),
        );
        assert_eq!(rec.n_alleles, 1);
        assert!(matches!(
            rec.verdict,
            Verdict::Collapsed | Verdict::LowDepth
        ));
    }

    #[test]
    fn partitions_over_declared_ploidy_ambig() {
        // 铁律 3：6 条各 1 份的可区分簇 vs 声明 P=4 → 矛盾如实 ambig，
        // 绝不静默截成 recalled×4（把矛盾藏进呈现层就是谎报的孪生兄弟）。
        let base = seq_of(17, 400);
        let mut c = Vec::new();
        let mut pls = Vec::new();
        for i in 0..6 {
            let pos: Vec<usize> = (0..6).map(|t| 30 + t * 40 + i * 5).collect();
            c.push(unitig(&mutate(&base, &pos), 0.7));
            pls.push(pl(i, 0, 400));
        }
        let rec = one(&c, region(0, 400, pls), 0.7, &params(4));
        assert_eq!(rec.verdict, Verdict::Ambig);
        assert_eq!(rec.n_alleles, 0);
        // 同一证据声明 P=6 → 自洽 recalled×6。
        let rec6 = one(
            &c,
            region(0, 400, (0..6).map(|i| pl(i, 0, 400)).collect()),
            0.7,
            &params(6),
        );
        assert_eq!(rec6.verdict, Verdict::Recalled);
        assert_eq!(rec6.n_alleles, 6);
    }

    #[test]
    fn integer_inconsistency_ambig() {
        // 铁律 4：4×1.4 份（Σround=4 vs round(5.6)=6 差 2）→ ambig 不出序列。
        let base = seq_of(19, 400);
        let mut c = Vec::new();
        let mut pls = Vec::new();
        for i in 0..4 {
            let pos: Vec<usize> = (0..8).map(|t| 20 + t * 45 + i * 7).collect();
            c.push(unitig(&mutate(&base, &pos), 1.4));
            pls.push(pl(i, 0, 400));
        }
        let rec = one(&c, region(0, 400, pls), 1.0, &params(6));
        assert_eq!(rec.verdict, Verdict::Ambig);
        assert_eq!(rec.n_alleles, 0);
    }

    #[test]
    fn over_ploidy_depth_ambig() {
        // 铁律 3 上界对偶：深度 5.3 份 vs 声明 P=4（+0.5 线）→ ambig。
        let base = seq_of(21, 300);
        let c = [unitig(&base, 5.3)];
        let rec = one(&c, region(0, 300, vec![pl(0, 0, 300)]), 1.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Ambig);
    }

    #[test]
    fn simplex_pair_1_of_4() {
        // simplex：1:3 两条可区分等位 → recalled，剂量 ≈1/≈3。
        let base = seq_of(23, 300);
        let alt = mutate(&base, &[40, 90]);
        let c = [unitig(&base, 3.0), unitig(&alt, 1.0)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)]),
            1.0,
            &params(4),
        );
        assert_eq!(rec.verdict, Verdict::Recalled);
        assert!((rec.parts[0].dosage - 3.0).abs() < 0.01);
        assert!((rec.parts[1].dosage - 1.0).abs() < 0.01);
    }

    #[test]
    fn empty_absent_and_lowdepth_honest() {
        let c = [unitig(&seq_of(29, 300), 1.0)];
        // 零摆放 → absence。
        let r0 = one(&c, region(0, 300, Vec::new()), 1.0, &params(4));
        assert_eq!(r0.verdict, Verdict::Absence);
        // 深度 <0.25·P·c → absence（P=4，cov0.5·300=150 <300·… 0.25·1200=300）。
        let cl = [unitig(&seq_of(31, 300), 0.5)];
        let r1 = one(&cl, region(0, 300, vec![pl(0, 0, 300)]), 1.0, &params(4));
        assert_eq!(r1.verdict, Verdict::Absence);
        // 单拷贝位点（声明 P=4）：1 份 = 缺 3 份 → lowdepth 如实降级。
        let r2 = one(&c, region(0, 300, vec![pl(0, 0, 300)]), 1.0, &params(4));
        assert_eq!(r2.verdict, Verdict::LowDepth);
        assert!((r2.dosage_total - 1.0).abs() < 0.01);
    }

    #[test]
    fn unlinked_fragments_never_inflate() {
        // 反虚报核心：窗口不相交的两段（无法证明不同）合并为一簇，
        // 绝不报 recalled×2；剂量如实合计。
        let a = seq_of(33, 150);
        let b = seq_of(37, 150);
        let c = [unitig(&a, 2.0), unitig(&b, 2.0)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 150), pl(1, 150, 150)]),
            1.0,
            &params(4),
        );
        assert_eq!(rec.n_alleles, 1);
        assert!(rec.parts[0].fragmented);
        assert!(!matches!(rec.verdict, Verdict::Recalled));
    }

    #[test]
    fn purged_alt_evidence_splits_locus() {
        // purge 快照回收：幸存 primary 与被删 alt（错配 2 处）分成两簇。
        let base = seq_of(41, 300);
        let alt = mutate(&base, &[60, 200]);
        let c = [unitig(&base, 2.0), unitig(&alt, 2.0)];
        let ev = vec![
            Ev {
                pl: pl(0, 0, 300),
                purged: false,
                pidx: 0,
            },
            Ev {
                pl: pl(1, 0, 300),
                purged: true,
                pidx: u32::MAX,
            },
        ];
        let crefs = ContigRefs::new(&c, &[]);
        let rec = recall_one(0, &ev, &crefs, 300, None, 1.0, &params(4), None, &[]);
        assert_eq!(rec.verdict, Verdict::Recalled);
        assert_eq!(rec.n_purged, 1);
        assert_eq!(rec.n_direct, 1);
    }

    #[test]
    fn deterministic_under_ev_input_order() {
        // ev 乱序（union-find 归并方向、组件枚举顺序都不影响输出）。
        let base = seq_of(43, 300);
        let x = mutate(&base, &[50]);
        let y = mutate(&base, &[200]);
        let c = [unitig(&x, 2.5), unitig(&y, 1.5)];
        let crefs = ContigRefs::new(&c, &[]);
        let run = |order: [Ev; 2]| {
            let r = recall_one(0, &order, &crefs, 300, None, 1.0, &params(4), None, &[]);
            (
                r.verdict,
                r.n_alleles,
                r.parts.iter().map(|p| p.dosage).collect::<Vec<_>>(),
                r.parts.iter().map(|p| p.het_sites).collect::<Vec<_>>(),
            )
        };
        let a = run([
            Ev {
                pl: pl(0, 0, 300),
                purged: false,
                pidx: 0,
            },
            Ev {
                pl: pl(1, 0, 300),
                purged: false,
                pidx: 1,
            },
        ]);
        let b = run([
            Ev {
                pl: pl(1, 0, 300),
                purged: false,
                pidx: 1,
            },
            Ev {
                pl: pl(0, 0, 300),
                purged: false,
                pidx: 0,
            },
        ]);
        assert_eq!(a, b);
    }

    #[test]
    fn full_pipeline_calibrates_and_recalls() {
        // recall_regions：q75 标定 + purged 归组 + 序列共识产出 + 表头契约。
        let base = seq_of(43, 300);
        let alt = mutate(&base, &[50, 120, 260]);
        let homo = seq_of(47, 300);
        let c = [unitig(&base, 2.0), unitig(&alt, 2.0), unitig(&homo, 4.0)];
        let regions = vec![
            region(0, 300, vec![pl(0, 0, 300)]), // alt 在 purge 快照里
            region(0, 300, vec![pl(2, 0, 300)]),
            region(0, 300, Vec::new()),
        ];
        let purge = PurgeResult {
            purged: vec![PurgedPlacement {
                region: 0,
                placement: pl(1, 0, 300),
                primary_contig: 0,
                class: PurgeClass::Allelic,
                identity: 0.99,
                overlap_bp: 300,
                shift: 0,
                het_sites: 3,
            }],
            ..PurgeResult::default()
        };
        let (recalls, lam_est) = recall_regions(&regions, &purge, &c, &params(4), 0.0, |_| None);
        // 两有位点列均深均 4.0（4 份 ×λ1） → q75=4.0 → λ̂=1.0。
        assert!((lam_est - 1.0).abs() < 0.01);
        assert_eq!(recalls[0].verdict, Verdict::Recalled);
        assert_eq!(recalls[0].parts.len(), 2);
        assert!(recalls[0].parts.iter().all(|pt| pt.consensus.is_some()));
        assert_eq!(recalls[1].verdict, Verdict::Collapsed);
        assert_eq!(recalls[2].verdict, Verdict::Absence);
        // 写出面：表头契约 + recalled 才进 fasta。
        let dir = std::env::temp_dir().join(format!("r2g_ploidy_test_{}", std::process::id()));
        let names = vec!["chr1".to_string()];
        let (nrow, nrec) =
            write_ploidy_tsv(&dir.join("p.tsv"), &names, &regions, &recalls, &params(4)).unwrap();
        assert_eq!((nrow, nrec), (3, 1));
        let tsv = std::fs::read_to_string(dir.join("p.tsv")).unwrap();
        assert!(tsv.starts_with("#ploidy v1\n"));
        let nfa = write_ploidy_alleles(&dir.join("p.fa"), &names, &regions, &recalls).unwrap();
        assert_eq!(nfa, 2);
        std::fs::remove_dir_all(&dir).ok();
    }

    fn part_with(cons: &[u8], dosage: f64) -> AllelePart {
        AllelePart {
            contigs: vec![0],
            depth: dosage * 10.0,
            dosage,
            het_sites: 1,
            fragmented: false,
            consensus: if cons.is_empty() {
                None
            } else {
                Some(cons.to_vec())
            },
            diff_ref: 0,
            ref_cmp: 0,
        }
    }

    #[test]
    fn part_consensus_honors_qstart_len_for_spliced_blocks() {
        // contig = AAAACCCC；placement 只覆盖后半块 CCCC，且投影到参考起点 0。
        // 错误实现会用整条 contig 投票并得到 AAAA。
        let contigs = vec![unitig(b"AAAACCCC", 10.0)];
        let crefs = ContigRefs::new(&contigs, &[]);
        let pl = TargetPlacement {
            qstart: 4,
            contig: 0,
            start: 0,
            len: 4,
            flip: false,
            anchors: 1,
            source: PlacementSource::Dna,
        };
        let ev = vec![Ev {
            pl,
            purged: false,
            pidx: 0,
        }];
        let part = part_with(b"", 1.0);
        let cons = part_consensus(&part, &ev, &crefs, 0, 4, 0.5);
        assert_eq!(cons, b"CCCC");
    }

    #[test]
    fn part_consensus_excludes_non_dna_sources() {
        // 同一条 contig 上同时有 DNA 与 spliced placement；只有 DNA 参与 ploidy 共识。
        let contigs = vec![unitig(b"AAAACCCC", 10.0)];
        let crefs = ContigRefs::new(&contigs, &[]);
        let dna = TargetPlacement {
            qstart: 0,
            contig: 0,
            start: 0,
            len: 4,
            flip: false,
            anchors: 1,
            source: PlacementSource::Dna,
        };
        let spliced = TargetPlacement {
            qstart: 4,
            contig: 0,
            start: 0,
            len: 4,
            flip: false,
            anchors: 1,
            source: PlacementSource::Spliced,
        };
        let ev = vec![
            Ev {
                pl: dna,
                purged: false,
                pidx: 0,
            },
            Ev {
                pl: spliced,
                purged: false,
                pidx: 1,
            },
        ];
        let part = part_with(b"", 1.0);
        let cons = part_consensus(&part, &ev, &crefs, 0, 4, 0.5);
        assert_eq!(cons, b"AAAA");
    }

    #[test]
    fn top2_pair_picks_max_diff_and_ties_earliest() {
        let parts = vec![
            part_with(b"AAAA", 2.0),
            part_with(b"AAAN", 1.0),
            part_with(b"TTTT", 1.0),
            part_with(b"TTTT", 3.0),
        ];
        // (0,1)：第 3 列 N 不可比 → 0 差异；(0,2)/(0,3) 均 4 差异并列 → 取 (i,j) 先见者。
        assert_eq!(top2_pair(&parts), Some((0, 2, 4)));
        assert_eq!(top2_pair(&parts[..1]), None);
        assert_eq!(top2_pair(&[]), None);
    }

    fn part_dr(cons: &[u8], dosage: f64, diff_ref: usize, ref_cmp: usize) -> AllelePart {
        let mut pt = part_with(cons, dosage);
        pt.diff_ref = diff_ref;
        pt.ref_cmp = ref_cmp;
        pt
    }

    #[test]
    fn order_sub_directs_by_ref_distance_with_honest_ties() {
        let close = part_dr(b"AAAA", 1.0, 3, 100);
        let far = part_dr(b"TTTT", 2.0, 40, 100);
        assert_eq!(order_sub(0, 1, &close, &far), (0, 1, 0));
        assert_eq!(order_sub(0, 1, &far, &close), (1, 0, 0));
        // 等距：打平，sub1 = A 序号小者（确定性来自序号，不假装距离定了方向）。
        let same = part_dr(b"TTTT", 1.0, 40, 100);
        assert_eq!(order_sub(0, 2, &far, &same), (0, 2, 1));
        // 任一侧无从计参考（ref_cmp=0）视同打平。
        let noscore = part_dr(b"AAAA", 1.0, 0, 0);
        assert_eq!(order_sub(1, 0, &close, &noscore), (1, 0, 1));
    }

    #[test]
    fn top2_writer_projects_pairs_into_sub_files() {
        let mk = |region: usize, verdict: Verdict, parts: Vec<AllelePart>| LocusRecall {
            region,
            verdict,
            n_alleles: parts.len(),
            dosage_total: parts.iter().map(|pt| pt.dosage).sum(),
            homol_d: 0.0,
            parts,
            n_direct: 2,
            n_purged: 0,
        };
        let recalls = vec![
            mk(
                0,
                Verdict::Recalled,
                vec![
                    part_dr(b"AAAA", 2.0, 40, 100),
                    part_dr(b"AAAN", 1.0, 5, 100),
                    part_dr(b"TTTT", 1.0, 8, 100),
                ],
            ),
            mk(
                1,
                Verdict::Recalled,
                vec![part_dr(b"AAAA", 1.0, 10, 50), part_dr(b"TTTT", 1.0, 10, 50)],
            ),
            mk(2, Verdict::Collapsed, vec![part_with(b"", 3.0)]),
            mk(3, Verdict::Ambig, Vec::new()),
            mk(
                4,
                Verdict::LowDepth,
                vec![part_with(b"AAAA", 1.0), part_with(b"TTTT", 1.0)],
            ),
            mk(5, Verdict::Absence, Vec::new()),
            mk(6, Verdict::Single, vec![part_with(b"", 1.0)]),
        ];
        let regions: Vec<TargetRegion> = (0..7).map(|i| region(i, i + 4, Vec::new())).collect();
        let names = vec!["chr1".to_string()];
        let dir = std::env::temp_dir().join(format!("r2g_top2_test_{}", std::process::id()));
        let (nrow, npair, ntie) = write_ploidy_top2(
            &dir.join("t2.tsv"),
            &dir.join("sub1.fa"),
            &dir.join("sub2.fa"),
            &names,
            &regions,
            &recalls,
        )
        .unwrap();
        // 进表 = recalled + collapsed + single；ambig/lowdepth/absence 拒之门外。
        assert_eq!((nrow, npair, ntie), (4, 2, 1));
        let tsv = std::fs::read_to_string(dir.join("t2.tsv")).unwrap();
        assert!(tsv.starts_with("#ploidy-top2 v1\n"));
        let hdr = tsv.lines().nth(1).unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(hdr.len(), 18);
        let cols = |locus: &str| -> Vec<String> {
            tsv.lines()
                .find(|l| l.starts_with(&format!("-\t{locus}\t")))
                .unwrap()
                .split('\t')
                .map(str::to_string)
                .collect()
        };
        // L1：top2 对 (A1,A3)（A2 仅 3 差异被过）；A3 距参考 8 < A1 距参考 40
        // → sub1=A3。列位：canvas/region/seqid/start/end/verdict/n_alleles/pick
        // /sub1/dosage_1/sub2/dosage_2/diff_sites/diff_ref_1/diff_ref_2/sub_tie/fragmented。
        let l1 = cols("locus1");
        assert_eq!(
            &l1[7..17],
            ["pair", "A3", "1.00", "A1", "2.00", "4", "8", "40", "0", "0"]
        );
        // L2：等距打平 → sub1 按 A 序号 = A1，sub_tie=1。
        let l2 = cols("locus2");
        assert_eq!(
            &l2[7..17],
            ["pair", "A1", "1.00", "A2", "1.00", "4", "10", "10", "1", "0"]
        );
        // L3 collapsed：单条行，sub 列全 "-"。
        let l3 = cols("locus3");
        assert_eq!(
            &l3[7..16],
            ["single", "A1", "3.00", "-", "-", "-", "-", "-", "-"]
        );
        let l7 = cols("locus7");
        assert_eq!(&l7[7..9], ["single", "A1"]);
        assert!(!tsv.contains("locus4") && !tsv.contains("locus5") && !tsv.contains("locus6"));
        let f1 = std::fs::read_to_string(dir.join("sub1.fa")).unwrap();
        let f2 = std::fs::read_to_string(dir.join("sub2.fa")).unwrap();
        assert!(f1.starts_with("#sub v1"));
        assert!(f2.starts_with("#sub v1"));
        // sub1：近参考侧 A3 + 打平 A1；sub2：对应配对侧；每条头带 sub=/pair_with=。
        assert_eq!(f1.matches('>').count(), 2);
        assert_eq!(f2.matches('>').count(), 2);
        assert!(f1.contains(">locus1_A3 ") && f1.contains(">locus2_A1 "));
        assert!(f2.contains(">locus1_A1 ") && f2.contains(">locus2_A2 "));
        assert!(!f1.contains("locus1_A2") && !f2.contains("locus1_A2"));
        let h13 = f1.lines().find(|l| l.starts_with(">locus1_A3")).unwrap();
        assert!(
            h13.contains("diff_ref=8") && h13.contains("sub=1") && h13.contains("pair_with=A1")
        );
        // 确定性：重跑逐字节一致。
        write_ploidy_top2(
            &dir.join("t2b.tsv"),
            &dir.join("t2b1.fa"),
            &dir.join("t2b2.fa"),
            &names,
            &regions,
            &recalls,
        )
        .unwrap();
        for (a, b) in [
            ("t2.tsv", "t2b.tsv"),
            ("sub1.fa", "t2b1.fa"),
            ("sub2.fa", "t2b2.fa"),
        ] {
            assert_eq!(
                std::fs::read(dir.join(a)).unwrap(),
                std::fs::read(dir.join(b)).unwrap(),
                "{a}"
            );
        }
        std::fs::remove_dir_all(&dir).ok();
    }
    #[test]
    fn gene_locus_prefers_dup_hap_on_ambiguous_overlap() {
        // 证据分派规则：单候选 rebase；跨两基因等 overlap 归两处；dup_hap 命中的
        // 成员独占；purged 快照同样入账并标 purged。
        let mk = |contig: usize, start: i64, len: usize| TargetPlacement {
            contig,
            start,
            len,
            qstart: 0,
            flip: false,
            anchors: 5,
            source: PlacementSource::Dna,
        };
        let slots = vec![
            GeneSlot {
                meta: 0,
                lo: 100,
                hi: 300,
                hap: None,
            },
            GeneSlot {
                meta: 1,
                lo: 400,
                hi: 600,
                hap: Some(5),
            },
        ];
        let only0 = mk(0, 100, 200);
        let tie = mk(1, 150, 400); // 与两基因各 150bp 重叠 → 并列最大
        let hap_p = mk(5, 150, 400); // contig=5 是 g1 的 hap → 仅归 g1
        let purge = PurgeResult {
            purged: vec![PurgedPlacement {
                region: 0,
                placement: mk(9, 400, 200),
                primary_contig: 9,
                class: PurgeClass::Allelic,
                identity: 0.99,
                overlap_bp: 200,
                shift: 0,
                het_sites: 0,
            }],
            ..PurgeResult::default()
        };
        let got = assign_region_gene_ev(
            &slots,
            &[only0, tie, hap_p],
            &[],
            0,
            &[0],
            &purge,
            &params(4),
            None,
        );
        let g0: Vec<(i64, bool)> = got[0].iter().map(|e| (e.pl.start, e.purged)).collect();
        assert_eq!(g0, vec![(0, false), (50, false)]);
        let g1: Vec<(i64, bool)> = got[1].iter().map(|e| (e.pl.start, e.purged)).collect();
        assert_eq!(got[1].len(), 3);
        assert_eq!(g1.iter().filter(|x| x.0 == -250).count(), 2); // tie + hap_p
        assert!(g1.contains(&(0, true))); // purged 快照 rebase 到 g1 起点
        assert!(
            !got[0].iter().any(|e| e.pl.contig == 5),
            "hap 命中独占：g0 不得拿 contig5"
        );
    }

    #[test]
    fn recall_gene_regions_splits_region_by_gene_body() {
        // 同一 region 里两个基因各自有等位证据：基因级应拆成两个 recalled×2；
        // 区域级混算不得把两个基因合成一个 recalled。
        let ref1 = seq_of(101, 1000);
        let ref2 = seq_of(202, 1000);
        // 两等位各自与参考不同（各 20 处突变、彼此错位 20bp：identity 0.98 <
        // 0.995 同源池门；都不等于参考 → 不落同源池，才构成两独立分簇）。
        let muts_a: Vec<usize> = (0..20).map(|i| 25 + i * 50).collect();
        let muts_b: Vec<usize> = (0..20).map(|i| 45 + i * 50).collect();
        let alt1 = mutate(&ref1, &muts_a);
        let alt1b = mutate(&ref1, &muts_b);
        let alt2 = mutate(&ref2, &muts_a);
        let alt2b = mutate(&ref2, &muts_b);
        let c = [
            unitig(&alt1, 1.0),
            unitig(&alt1b, 1.0),
            unitig(&alt2, 1.0),
            unitig(&alt2b, 1.0),
        ];
        let mut reg = region(0, 4000, Vec::new());
        reg.def.genes = vec![
            Gene {
                seqid: "chr1".into(),
                start: 500,
                end: 1500,
                name: "g1".into(),
                strand: '+',
            },
            Gene {
                seqid: "chr1".into(),
                start: 2500,
                end: 3500,
                name: "g2".into(),
                strand: '+',
            },
        ];
        reg.placements = vec![
            pl(0, 500, 1000),
            pl(1, 500, 1000),
            pl(2, 2500, 1000),
            pl(3, 2500, 1000),
        ];
        let refwin = |si: usize, s: i64, e: i64| -> Option<Vec<u8>> {
            if si != 0 {
                return None;
            }
            if s == 500 && e == 1500 {
                Some(ref1.clone())
            } else if s == 2500 && e == 3500 {
                Some(ref2.clone())
            } else {
                None
            }
        };
        let (reg_rec, _) = recall_regions(
            &[reg.clone()],
            &PurgeResult::default(),
            &c,
            &params(4),
            0.0,
            |_| None,
        );
        assert_ne!(reg_rec[0].verdict, Verdict::Recalled);
        let (metas, recalls, lam) = recall_gene_regions(
            &[reg],
            &PurgeResult::default(),
            &c,
            None,
            &params(4),
            0.0,
            refwin,
            None,
        );
        assert_eq!(metas.len(), 2);
        assert_eq!(recalls.len(), 2);
        assert!((lam - 0.5).abs() < 1e-6, "lam={lam}");
        assert_eq!(
            (metas[0].gene.as_str(), metas[0].start, metas[0].end),
            ("g1", 500, 1500)
        );
        assert_eq!(
            (metas[1].gene.as_str(), metas[1].start, metas[1].end),
            ("g2", 2500, 3500)
        );
        for r in &recalls {
            assert_eq!(r.verdict, Verdict::Recalled, "{:?}", r.verdict);
            assert_eq!(r.n_alleles, 2);
            assert!(r.parts.iter().all(|pt| pt.consensus.is_some()));
        }
        // g1 两等位到参考的差异：各 20 处突变（与参考的距离相等 → 打平由序号定向）
        let d: Vec<usize> = recalls[0].parts.iter().map(|p| p.diff_ref).collect();
        assert_eq!(d, vec![20, 20]);
        // 写出面：基因名进 tsv/top2/sub 头。
        let dir = std::env::temp_dir().join(format!("r2g_ploidy_gene_test_{}", std::process::id()));
        let names = vec!["chr1".to_string()];
        let (nrow, nrec) =
            write_ploidy_tsv_genes(&dir.join("p.tsv"), &names, &metas, &recalls, &params(4))
                .unwrap();
        assert_eq!((nrow, nrec), (2, 2));
        let tsv = std::fs::read_to_string(dir.join("p.tsv")).unwrap();
        assert!(tsv
            .lines()
            .nth(2)
            .unwrap()
            .starts_with("g1\tchr1\t500\t1500\t4\t2"));
        let (trow, tpair, _) = write_ploidy_top2_genes(
            &dir.join("t.tsv"),
            &dir.join("s1.fa"),
            &dir.join("s2.fa"),
            &names,
            &metas,
            &recalls,
        )
        .unwrap();
        assert_eq!((trow, tpair), (2, 2));
        let s1 = std::fs::read_to_string(dir.join("s1.fa")).unwrap();
        assert!(s1.lines().any(|l| l.starts_with(">g1_A")));
        assert!(s1.lines().any(|l| l.starts_with(">g2_A")));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn locus_metas_from_genes_dedups_labels() {
        let names = vec!["chr1".to_string()];
        let genes = vec![
            GeneLocusMeta {
                gene: "g1".into(),
                seqid_idx: 0,
                start: 0,
                end: 10,
                region: 0,
            },
            GeneLocusMeta {
                gene: "g1".into(),
                seqid_idx: 0,
                start: 20,
                end: 30,
                region: 0,
            },
            GeneLocusMeta {
                gene: "g2".into(),
                seqid_idx: 0,
                start: 40,
                end: 50,
                region: 0,
            },
        ];
        let metas = locus_metas_from_genes(&names, &genes);
        let labels: Vec<&str> = metas.iter().map(|m| m.label.as_str()).collect();
        assert_eq!(labels, vec!["g1", "g1_2", "g2"]);
        assert_eq!(
            (metas[0].seqid.as_str(), metas[0].start, metas[0].end),
            ("chr1", 0, 10)
        );
    }
    #[test]
    fn short_contig_inside_body_counts_when_short_gate_on() {
        // 短基因/碎片化场景：两条 40bp 等位 contig 完整落在 150bp 体域内。
        // 旧口径（short_overlap_bp=0）被 60bp 门槛整体丢弃 → absence；
        // 开启短证据门（30）后整条入证据、按 30bp 比对接通 → recalled×2。
        let body = seq_of(11, 150);
        let a = mutate(&body, &[55, 65]);
        let b = mutate(&body, &[60, 70]);
        let mut r = region(0, 150, vec![pl(0, 50, 40), pl(1, 50, 40)]);
        r.seq = body;
        let c = [unitig(&a[50..90], 2.0), unitig(&b[50..90], 2.0)];
        let old = one(&c, r.clone(), 1.0, &params(4));
        assert_eq!(old.verdict, Verdict::Absence, "{:?}", old.verdict);
        let mut ps = params(4);
        ps.short_overlap_bp = 30;
        let got = one(&c, r, 1.0, &ps);
        assert_eq!(got.verdict, Verdict::Recalled, "{:?}", got);
        assert_eq!(got.n_alleles, 2);
        assert!(
            got.parts.iter().all(|pt| (pt.dosage - 2.0).abs() < 1e-6),
            "{:?}",
            got.parts
        );
    }
    #[test]
    fn local_asm_extra_evidence_rescues_primary_absent_gene() {
        // 主证据为空（direct=0 的 absence）的基因，可由局部组装 contig 证据补回。
        // 证据源走独立 extra 索引空间（main.len() + idx），不动主 placements。
        use crate::localasm::LocalAsmEvidence;
        let refseq = seq_of(77, 300);
        let a = mutate(&refseq, &[60, 90, 150, 210]);
        let b = mutate(&refseq, &[70, 100, 160, 220]);
        let mut reg = region(0, 300, Vec::new());
        reg.def.genes = vec![Gene {
            seqid: "chr1".into(),
            start: 0,
            end: 300,
            name: "g1".into(),
            strand: '+',
        }];
        let extra = LocalAsmEvidence {
            unitigs: vec![unitig(&a, 2.0), unitig(&b, 2.0)],
            placements: vec![vec![pl(0, 0, 300), pl(1, 0, 300)]],
            read_cols: None,
            phase_links: Vec::new(),
        };
        let refwin = |si: usize, s: i64, e: i64| -> Option<Vec<u8>> {
            (si == 0 && s == 0 && e == 300).then(|| refseq.clone())
        };
        let (_, r0, _) = recall_gene_regions(
            &[reg.clone()],
            &PurgeResult::default(),
            &[],
            None,
            &params(4),
            2.0,
            refwin,
            None,
        );
        assert_eq!(r0[0].verdict, Verdict::Absence, "{:?}", r0[0]);
        let (_, r1, _) = recall_gene_regions(
            &[reg],
            &PurgeResult::default(),
            &[],
            Some(&extra),
            &params(4),
            2.0,
            refwin,
            None,
        );
        assert_eq!(r1[0].verdict, Verdict::Recalled, "{:?}", r1[0]);
        assert_eq!(r1[0].n_alleles, 2);
        assert!(r1[0].parts.iter().all(|pt| (pt.dosage - 2.0).abs() < 1e-6));
    }
    #[test]
    fn ref_allele_evidence_rescues_divergent_plus_reference_pair() {
        // 2 份分化等位 + 1 份参考样等位：判别列上同源摆放直接支持参考碱基，
        // opt-in 后参考样共识作为独立等位入簇，lowdepth → recalled×2。
        let refseq = seq_of(9, 300);
        let alt = mutate(&refseq, &[50, 120, 260]);
        let r = region_with_seq(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)], refseq.clone());
        let c = [unitig(&refseq, 1.0), unitig(&alt, 2.0)];
        let mut p = params(4);
        let old = one(&c, r.clone(), 1.0, &p);
        assert_eq!(old.verdict, Verdict::LowDepth);
        assert_eq!(old.n_alleles, 1);
        p.ref_allele = true;
        let got = one(&c, r, 1.0, &p);
        assert_eq!(got.verdict, Verdict::Recalled, "{:?}", got);
        assert_eq!(got.n_alleles, 2);
        assert!(
            (got.dosage_total - 3.0).abs() < 1e-6,
            "{:.3}",
            got.dosage_total
        );
        assert!((got.parts[0].dosage - 2.0).abs() < 1e-6);
        assert!((got.parts[1].dosage - 1.0).abs() < 1e-6);
        assert_eq!(got.homol_d, 0.0, "同源池被消费为参考等位后不双计");
    }

    #[test]
    fn ref_allele_not_inferred_from_conserved_only_hom() {
        // 同源摆放只在保守侧翼、未覆盖分化块的判别列：不得凭空造参考等位。
        let refseq = seq_of(7, 300);
        let a = mutate(&refseq, &[50, 80, 110]);
        let b = mutate(&refseq, &[60, 90, 120]);
        let mut r = region(
            0,
            300,
            vec![pl(0, 0, 80), pl(3, 220, 80), pl(1, 80, 140), pl(2, 80, 140)],
        );
        r.seq = refseq.clone();
        let c = [
            unitig(&refseq[..80], 2.0),
            unitig(&a[80..220], 1.0),
            unitig(&b[80..220], 1.0),
            unitig(&refseq[220..], 2.0),
        ];
        let mut p = params(4);
        p.ref_allele = true;
        let got = one(&c, r, 1.0, &p);
        assert_eq!(got.verdict, Verdict::LowDepth, "{:?}", got);
        assert_eq!(got.n_alleles, 2);
        assert!((got.homol_d - 2.0).abs() < 1e-6);
    }
    #[test]
    fn read_backed_ref_allele_rescues_single_cluster_lowdepth() {
        // 同源 contig 只盖保守侧翼（不覆盖中间区分列），contig 考据失败；
        // 锚定 reads 在 3 个区分列上 ref/alt 支持 35/25，可估出参考等位剂量
        // 1.2×35/25=1.68，总剂量 2.88≥2.4 且铁律 4 通过 → recalled×2。
        let refseq = seq_of(11, 300);
        let alt = mutate(&refseq, &[100, 150, 200]);
        let reg = region_with_seq(
            0,
            300,
            vec![pl(0, 0, 300), pl(1, 0, 80), pl(2, 220, 80)],
            refseq.clone(),
        );
        let c = [
            unitig(&alt, 1.2),
            unitig(&refseq[..80], 2.0),
            unitig(&refseq[220..], 2.0),
        ];
        let mut data = vec![0u8; 300 * 4];
        for idx in [100usize, 150, 200] {
            let ri = bidx(refseq[idx]).unwrap();
            let ai = bidx(alt[idx]).unwrap();
            data[idx * 4 + ri] = 35;
            data[idx * 4 + ai] = 25;
        }
        let rc = ReadColsView {
            data: &data,
            off: 0,
        };
        let mut p = params(4);
        p.ref_allele = true;
        let no_read = one_rc(&c, reg.clone(), 1.0, &p, None);
        assert_eq!(no_read.verdict, Verdict::LowDepth, "{:?}", no_read);
        p.read_ref = true;
        let got = one_rc(&c, reg.clone(), 1.0, &p, Some(rc));
        assert_eq!(got.verdict, Verdict::Recalled, "{:?}", got);
        assert_eq!(got.n_alleles, 2);
        assert!(
            (got.dosage_total - 2.88).abs() < 1e-6,
            "{:.3}",
            got.dosage_total
        );
        assert_eq!(got.homol_d, 0.0);
        let ref_part = got
            .parts
            .iter()
            .find(|pt| pt.consensus.is_some())
            .expect("read-backed ref allele carries prebuilt consensus");
        let cons = ref_part.consensus.as_ref().unwrap();
        for idx in [100usize, 150, 200] {
            assert_eq!(cons[idx], refseq[idx]);
        }
        // 若 reads 只有 alt 碱基（无参考支持），不得触发。
        let mut data_alt = vec![0u8; 300 * 4];
        for idx in [100usize, 150, 200] {
            let ai = bidx(alt[idx]).unwrap();
            data_alt[idx * 4 + ai] = 60;
        }
        let rc_alt = ReadColsView {
            data: &data_alt,
            off: 0,
        };
        let got_alt = one_rc(&c, reg, 1.0, &p, Some(rc_alt));
        assert_eq!(got_alt.verdict, Verdict::LowDepth, "{:?}", got_alt);
    }
    #[test]
    fn read_phase_links_bridge_unlinked_fragments_without_conflict_merge() {
        // 两个不重叠块各有一对冲突等位；无连锁时 merge 循环任意合并并标
        // fragmented，有 read 连锁时按同等位跨块成组且 fragmented=false。
        let x1 = seq_of(51, 100);
        let y1 = mutate(&x1, &[20, 70]);
        let x2 = seq_of(53, 100);
        let y2 = mutate(&x2, &[30, 80]);
        let c = [
            unitig(&x1, 2.0),
            unitig(&y1, 2.0),
            unitig(&x2, 2.0),
            unitig(&y2, 2.0),
        ];
        let pls = [
            pl(0, 0, 100),
            pl(1, 0, 100),
            pl(2, 200, 100),
            pl(3, 200, 100),
        ];
        let ev: Vec<Ev> = pls
            .iter()
            .enumerate()
            .map(|(i, x)| Ev {
                pl: x.clone(),
                purged: false,
                pidx: i as u32,
            })
            .collect();
        let crefs = ContigRefs::new(&c, &[]);
        let no_links = recall_one(0, &ev, &crefs, 300, None, 1.0, &params(4), None, &[]);
        assert_eq!(no_links.verdict, Verdict::Recalled);
        assert!(no_links.parts.iter().any(|p| p.fragmented));
        let links = [(0u32, 2u32), (1, 3)];
        let linked = recall_one(0, &ev, &crefs, 300, None, 1.0, &params(4), None, &links);
        assert_eq!(linked.verdict, Verdict::Recalled);
        assert_eq!(linked.n_alleles, 2);
        assert!(linked.parts.iter().all(|p| !p.fragmented));
        let groups: Vec<Vec<usize>> = linked.parts.iter().map(|p| p.contigs.clone()).collect();
        assert!(
            groups.contains(&vec![0, 2]) && groups.contains(&vec![1, 3]),
            "{groups:?}"
        );
    }

    #[test]
    fn read_phase_links_refuse_conflicting_components() {
        // 直接冲突的两条等位不得被 read 连锁边合并。
        let base = seq_of(55, 300);
        let alt = mutate(&base, &[60, 200]);
        let c = [unitig(&base, 3.0), unitig(&alt, 1.0)];
        let pls = [pl(0, 0, 300), pl(1, 0, 300)];
        let ev: Vec<Ev> = pls
            .iter()
            .enumerate()
            .map(|(i, x)| Ev {
                pl: x.clone(),
                purged: false,
                pidx: i as u32,
            })
            .collect();
        let crefs = ContigRefs::new(&c, &[]);
        let r = recall_one(0, &ev, &crefs, 300, None, 1.0, &params(4), None, &[(0, 1)]);
        assert_eq!(r.verdict, Verdict::Recalled);
        assert_eq!(r.n_alleles, 2);
        assert!(r.parts.iter().all(|p| !p.fragmented));
    }

    #[test]
    fn unlinked_merge_bitset_matches_naive_greedy_order() {
        fn naive(
            mut comps: Vec<(Vec<usize>, bool)>,
            comparable: &[(usize, usize)],
        ) -> Vec<(Vec<usize>, bool)> {
            loop {
                let mut hit: Option<(usize, usize)> = None;
                'outer: for ai in 0..comps.len() {
                    for bi in ai + 1..comps.len() {
                        let linked = comparable.iter().any(|(i, j)| {
                            (comps[ai].0.contains(i) && comps[bi].0.contains(j))
                                || (comps[ai].0.contains(j) && comps[bi].0.contains(i))
                        });
                        if !linked {
                            hit = Some((ai, bi));
                            break 'outer;
                        }
                    }
                }
                let Some((ai, bi)) = hit else { break };
                let (mut m, _) = comps.remove(bi);
                m.append(&mut comps[ai].0);
                m.sort_unstable();
                comps[ai].0 = m;
                comps[ai].1 = true;
            }
            comps
        }
        fn next(x: &mut u64) -> usize {
            *x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (*x >> 33) as usize
        }
        let mut seed = 0x9e3779b97f4a7c15u64;
        for _ in 0..300 {
            let n = 1 + next(&mut seed) % 12;
            let ng = 1 + next(&mut seed) % 5;
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); ng];
            for i in 0..n {
                groups[next(&mut seed) % ng].push(i);
            }
            let mut comps: Vec<(Vec<usize>, bool)> = groups
                .into_iter()
                .filter(|g| !g.is_empty())
                .map(|mut g| {
                    let frag = next(&mut seed).is_multiple_of(3);
                    g.sort_unstable();
                    (g, frag)
                })
                .collect();
            comps.sort_by_key(|(m, _)| m[0]);
            let mut comparable = Vec::new();
            for i in 0..n {
                for j in i + 1..n {
                    if next(&mut seed) % 5 < 2 {
                        comparable.push((i, j));
                    }
                }
            }
            let got = merge_unlinked_comps(comps.clone(), &comparable, n);
            let want = naive(comps, &comparable);
            assert_eq!(got, want, "comparable={comparable:?}");
        }
    }
}

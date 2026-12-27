//! 无参考救援候选的 primary/alt 分组。
//!
//! ORF 通道的候选没有参考坐标，无法像 `allele.rs` 那样按 region 坐标成组；
//! 但同一 locus 的两条等位 contig 仍然共享大量 k-mer。本模块用 canonical
//! k-mer 倒排索引找候选对，再用 k-mer 位置估计无坐标的偏移/朝向，在重叠段
//! 上做碱基一致性、复杂度、长度/覆盖度门控，最后每个 locus 选一条 primary，
//! 其余 alt 单独输出，不进入主 `target_novel.fa`。
//!
//! 分组是"primary 直连"而非传递闭包：每条 alt 必须直接通过 primary 的复验，
//! 避免 A~B、B~C 但 A 与 C 是旁系同源时被并进同一组。

use std::cmp::Ordering;

use rustc_hash::{FxHashMap, FxHashSet};

use reseq_kmer::kmer;

use crate::target::{NovelAlleleMember, NovelPlacement, PlacementSource};
use crate::types::Unitig;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NovelAlleleClass {
    /// 同一 locus 的两条替代等位（长度接近，非包含）。
    Allelic,
    /// 一条 contig 被另一条包含，属于冗余片段。
    Contained,
}

impl NovelAlleleClass {
    pub fn as_str(self) -> &'static str {
        match self {
            NovelAlleleClass::Allelic => "allelic",
            NovelAlleleClass::Contained => "contained",
        }
    }
}

#[derive(Debug, Clone)]
pub struct NovelAlleleGroup {
    pub id: usize,
    /// primary 的 contig id（不是 novel 下标）。
    pub primary_contig: usize,
    pub alt_contigs: Vec<usize>,
    /// 组内 alt 与 primary 的最低一致性。
    pub identity: f64,
    /// 组内所有 alt 参与比较的碱基总数。
    pub overlap_bp: usize,
    pub class: NovelAlleleClass,
}

#[derive(Debug, Clone, Default)]
pub struct NovelAlleleStats {
    /// 含至少一条 alt 的组数。
    pub groups: usize,
    pub alt_contigs: usize,
    pub alt_bp: u64,
}

#[derive(Debug, Clone)]
pub struct NovelAlleleResult {
    pub primary: Vec<NovelPlacement>,
    pub alt: Vec<NovelPlacement>,
    pub groups: Vec<NovelAlleleGroup>,
    pub stats: NovelAlleleStats,
}

#[derive(Debug, Clone, Copy)]
pub struct NovelAlleleParams {
    pub enabled: bool,
    /// 候选对的 k-mer 大小；13 对 90% 一致度的等位仍保留约 1/4 的 k-mer。
    pub k: usize,
    /// canonical k-mer 抽样分母（2 = 约一半 k-mer；按 k-mer 值而非位置抽样，
    /// 保证反向互补的等位仍共享同一批 k-mer）。
    pub stride: usize,
    /// 单个 k-mer 最多允许出现在多少条候选 contig 中；更高的视为重复序列。
    pub max_postings: usize,
    /// 候选对至少共享的 k-mer 数（去重后）。
    pub min_shared_kmers: usize,
    /// 判定等位所需的最低碱基一致性。
    pub min_identity: f64,
    /// 重叠至少为较短 contig 的比例。
    pub min_overlap: f64,
    /// 重叠绝对长度下限。
    pub min_overlap_bp: usize,
    /// 重叠区 8-mer 多样性下限。
    pub min_complexity: f64,
    /// 包含关系判定的坐标容差（bp）。
    pub max_shift: i64,
    /// 样本覆盖峰 λ（0 = 跳过覆盖度门控）。
    pub coverage_peak: f64,
    /// alt 覆盖度上限 = λ × 该比例；全深度重复不参与等位分组。
    pub max_cov_frac: f64,
}

impl Default for NovelAlleleParams {
    fn default() -> Self {
        NovelAlleleParams {
            enabled: true,
            k: 13,
            stride: 2,
            max_postings: 64,
            min_shared_kmers: 8,
            min_identity: 0.90,
            min_overlap: 0.80,
            min_overlap_bp: 60,
            min_complexity: 0.50,
            max_shift: 10,
            coverage_peak: 0.0,
            max_cov_frac: 0.70,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Posting {
    kmer: u64,
    /// novel 候选下标（不是 contig id）。
    novel: u32,
    pos: u32,
    /// 该窗口的 canonical k-mer 是否为反向互补。
    rev: bool,
}

#[derive(Clone, Copy)]
struct PairMetric {
    identity: f64,
    overlap_bp: usize,
    /// 对齐变换：plus `b = a + offset`；reverse `b = offset - a`。
    offset: i64,
    reverse: bool,
    /// b 的完整区间是否落在 a 内（用于 contained 分类）。
    b_contained: bool,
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

fn base_idx(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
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

/// 8-mer 多样性（distinct canonical / 总数），跳过非 ACGT。
fn complexity_slice(seq: &[u8]) -> f64 {
    let mut seen: FxHashSet<u64> = FxHashSet::default();
    let mut total = 0usize;
    let mut code = 0u64;
    let mut n = 0u8;
    for &b in seq {
        let Some(v) = base_idx(b) else {
            code = 0;
            n = 0;
            continue;
        };
        code = ((code << 2) | v as u64) & 0xFFFF;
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

/// 在给定偏移/朝向下比较两条完整序列；返回 (matches, valid, a_start, a_end, b_start, b_end)。
fn align_stats(
    a: &[u8],
    b: &[u8],
    offset: i64,
    reverse: bool,
) -> Option<(usize, usize, usize, usize, usize, usize)> {
    let (astart, aend, bstart, bend) = if !reverse {
        let s = 0i64.max(-offset);
        let e = (a.len() as i64).min(b.len() as i64 - offset);
        if e <= s {
            return None;
        }
        (s, e, s + offset, e + offset)
    } else {
        // b = offset - a
        let s = 0i64.max(offset - (b.len() as i64 - 1));
        let e = ((a.len() as i64 - 1).min(offset) + 1).max(0);
        if e <= s {
            return None;
        }
        let bs = offset - (e - 1);
        let be = offset - s + 1;
        (s, e, bs, be)
    };
    if astart < 0 || aend > a.len() as i64 || bstart < 0 || bend > b.len() as i64 {
        return None;
    }
    let mut matches = 0usize;
    let mut valid = 0usize;
    for ia in astart..aend {
        let ib = if !reverse { ia + offset } else { offset - ia };
        let x = a[ia as usize];
        let mut y = b[ib as usize];
        if reverse {
            y = comp(y);
        }
        if base_idx(x).is_some() && base_idx(y).is_some() {
            valid += 1;
            if x == y {
                matches += 1;
            }
        }
    }
    Some((
        matches,
        valid,
        astart as usize,
        aend as usize,
        bstart as usize,
        bend as usize,
    ))
}

/// 用共享 k-mer 的位置估计 a→b 的偏移。返回 (offset, reverse, support)。
fn estimate_offset(
    a: &[u8],
    b_novel: u32,
    k: usize,
    stride: usize,
    max_postings: usize,
    postings: &[Posting],
) -> Option<(i64, bool, u32)> {
    let mut hist: FxHashMap<(bool, i64), u32> = FxHashMap::default();
    let mut seen: FxHashSet<u64> = FxHashSet::default();
    kmer::for_each_kmer_pos(a, k, |pos, canon, rev_a| {
        if canon as usize % stride != 0 || !seen.insert(canon) {
            return;
        }
        let lo = postings.partition_point(|x| x.kmer < canon);
        let hi = postings.partition_point(|x| x.kmer <= canon);
        if hi <= lo || hi - lo > max_postings {
            return;
        }
        for p in &postings[lo..hi] {
            if p.novel != b_novel {
                continue;
            }
            let (rev, off) = if p.rev == rev_a {
                (false, p.pos as i64 - pos as i64)
            } else {
                (true, pos as i64 + p.pos as i64 + k as i64 - 1)
            };
            *hist.entry((rev, off)).or_insert(0) += 1;
        }
    });
    let mut best: Option<((bool, i64), u32)> = None;
    for (key, support) in hist {
        let better = match best {
            None => true,
            Some((bk, bs)) => {
                support > bs
                    || (support == bs
                        && (key.1.abs() < bk.1.abs() || (key.1.abs() == bk.1.abs() && key < bk)))
            }
        };
        if better {
            best = Some((key, support));
        }
    }
    let ((rev, off), support) = best?;
    // 单个重复 k-mer 的偶然位置不足以定位。
    (support >= 3).then_some((off, rev, support))
}

fn verify_pair(
    contigs: &[Unitig],
    novel: &[NovelPlacement],
    postings: &[Posting],
    a: u32,
    b: u32,
    p: &NovelAlleleParams,
) -> Option<PairMetric> {
    let ua = &contigs[novel[a as usize].contig];
    let ub = &contigs[novel[b as usize].contig];
    if ua.cov_mean > 0.0 && ub.cov_mean > 0.0 && p.coverage_peak > 0.0 {
        let lim = p.coverage_peak * p.max_cov_frac;
        if ua.cov_mean > lim || ub.cov_mean > lim {
            return None;
        }
        let hi = ua.cov_mean.max(ub.cov_mean);
        let lo = ua.cov_mean.min(ub.cov_mean);
        if hi / lo > 3.0 {
            return None;
        }
    }
    let (offset, reverse, _support) =
        estimate_offset(&ua.seq, b, p.k, p.stride, p.max_postings, postings)?;
    let (matches, valid, a_start, a_end, b_start, b_end) =
        align_stats(&ua.seq, &ub.seq, offset, reverse)?;
    if valid == 0 {
        return None;
    }
    let min_len = ua.seq.len().min(ub.seq.len());
    let need = ((min_len as f64 * p.min_overlap).ceil() as usize).max(p.min_overlap_bp);
    if valid < need {
        return None;
    }
    let identity = matches as f64 / valid as f64;
    if identity < p.min_identity {
        return None;
    }
    let ca = complexity_slice(&ua.seq[a_start..a_end]);
    let cb = complexity_slice(&ub.seq[b_start..b_end]);
    if ca.min(cb) < p.min_complexity {
        return None;
    }

    let (bs, be) = if !reverse {
        (-offset, ub.seq.len() as i64 - offset)
    } else {
        (offset - (ub.seq.len() as i64 - 1), offset + 1)
    };
    let tol = p.max_shift;
    let b_contained = bs >= -tol && be <= ua.seq.len() as i64 + tol;
    if !b_contained {
        let min_len = ua.seq.len().min(ub.seq.len()) as f64;
        let max_len = ua.seq.len().max(ub.seq.len()) as f64;
        if min_len / max_len < p.min_overlap {
            return None;
        }
    }
    Some(PairMetric {
        identity,
        overlap_bp: valid,
        offset,
        reverse,
        b_contained,
    })
}

/// 把无参考救援候选按同一 locus 分组；返回 primary、alt 和组信息。
///
/// `novel` 的输入顺序必须已确定（target 阶段按 region/start/contig 排序）。
/// 输出 primary/alt 都保持输入顺序，组号按 primary 在输入中的顺序分配。
pub fn group_novel_alleles(
    contigs: &[Unitig],
    novel: &[NovelPlacement],
    p: &NovelAlleleParams,
) -> NovelAlleleResult {
    if !p.enabled || novel.len() < 2 || p.k < 5 || p.min_identity <= 0.0 {
        return NovelAlleleResult {
            primary: novel.to_vec(),
            alt: Vec::new(),
            groups: Vec::new(),
            stats: NovelAlleleStats::default(),
        };
    }
    let n = novel.len();

    // ---- 1. 采样并建倒排索引（每个 contig 每个 k-mer 只保留最左位置） ----
    let mut postings: Vec<Posting> = Vec::new();
    for (ni, npl) in novel.iter().enumerate() {
        let seq = &contigs[npl.contig].seq;
        let mut sketch: Vec<(u64, u32, bool)> = Vec::new();
        kmer::for_each_kmer_pos(seq, p.k, |pos, canon, rev| {
            if canon as usize % p.stride == 0 {
                sketch.push((canon, pos as u32, rev));
            }
        });
        sketch.sort_unstable();
        sketch.dedup_by_key(|x| x.0);
        for (kmer, pos, rev) in sketch {
            postings.push(Posting {
                kmer,
                novel: ni as u32,
                pos,
                rev,
            });
        }
    }
    postings.sort_unstable();

    // ---- 2. 共享 k-mer 计数，只保留达到阈值的候选对 ----
    let mut pair_counts: FxHashMap<(u32, u32), u32> = FxHashMap::default();
    let mut i = 0usize;
    while i < postings.len() {
        let mut j = i + 1;
        while j < postings.len() && postings[j].kmer == postings[i].kmer {
            j += 1;
        }
        let group = &postings[i..j];
        if group.len() >= 2 && group.len() <= p.max_postings {
            for x in 0..group.len() {
                for y in x + 1..group.len() {
                    let (a, b) = (group[x].novel, group[y].novel);
                    if a == b {
                        continue;
                    }
                    let key = if a < b { (a, b) } else { (b, a) };
                    *pair_counts.entry(key).or_insert(0) += 1;
                }
            }
        }
        i = j;
    }
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
    for (&(a, b), &cnt) in &pair_counts {
        if cnt >= p.min_shared_kmers as u32 {
            adj[a as usize].push(b);
            adj[b as usize].push(a);
        }
    }
    for v in &mut adj {
        v.sort_unstable();
        v.dedup();
    }

    // ---- 3. 按 primary 优先级贪心分配（每条 alt 必须直连 primary） ----
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        let na = &novel[a];
        let nb = &novel[b];
        let ua = &contigs[na.contig];
        let ub = &contigs[nb.contig];
        ub.seq
            .len()
            .cmp(&ua.seq.len())
            .then_with(|| source_rank(na.source).cmp(&source_rank(nb.source)))
            .then_with(|| nb.orf_aa.cmp(&na.orf_aa))
            .then_with(|| nb.links.cmp(&na.links))
            .then_with(|| {
                ub.cov_mean
                    .partial_cmp(&ua.cov_mean)
                    .unwrap_or(Ordering::Equal)
            })
            .then_with(|| na.contig.cmp(&nb.contig))
    });
    let rank: Vec<usize> = {
        let mut r = vec![0usize; n];
        for (pos, &ni) in order.iter().enumerate() {
            r[ni] = pos;
        }
        r
    };

    let mut group_of = vec![usize::MAX; n];
    let mut group_primary: Vec<usize> = Vec::new();
    let mut group_alts: Vec<Vec<usize>> = Vec::new();
    let mut metric_cache: FxHashMap<(u32, u32), Option<PairMetric>> = FxHashMap::default();

    for &ni in &order {
        let mut best: Option<usize> = None;
        for &nb in &adj[ni] {
            let g = group_of[nb as usize];
            if g == usize::MAX {
                continue;
            }
            let prim = group_primary[g];
            if prim == ni {
                continue;
            }
            let key = if prim < ni {
                (prim as u32, ni as u32)
            } else {
                (ni as u32, prim as u32)
            };
            let metric = metric_cache.entry(key).or_insert_with(|| {
                // 缓存按无向 key 存，但复验方向必须是 primary→alt。
                verify_pair(contigs, novel, &postings, prim as u32, ni as u32, p)
            });
            if metric.is_none() {
                continue;
            }
            // 同一候选可能连着多个已建组；选 primary 优先级最高（rank 最小）的组。
            best = match best {
                None => Some(g),
                Some(bg) => {
                    if rank[group_primary[g]] < rank[group_primary[bg]] {
                        Some(g)
                    } else {
                        Some(bg)
                    }
                }
            };
        }
        match best {
            Some(g) => {
                group_of[ni] = g;
                group_alts[g].push(ni);
            }
            None => {
                let g = group_primary.len();
                group_of[ni] = g;
                group_primary.push(ni);
                group_alts.push(Vec::new());
            }
        }
    }

    // ---- 4. 只保留 primary；alt 单独输出 ----
    let mut is_alt = vec![false; n];
    for alts in &group_alts {
        for &mi in alts {
            is_alt[mi] = true;
        }
    }
    let mut primary: Vec<NovelPlacement> = Vec::with_capacity(n);
    let mut primary_slot = vec![usize::MAX; n];
    for (ni, np) in novel.iter().enumerate() {
        if !is_alt[ni] {
            primary_slot[ni] = primary.len();
            primary.push(np.clone());
        }
    }

    let mut alt: Vec<NovelPlacement> = Vec::new();
    let mut new_groups: Vec<(usize, NovelAlleleGroup)> = Vec::new();
    for g in 0..group_primary.len() {
        if group_alts[g].is_empty() {
            continue;
        }
        let pi = group_primary[g];
        let pp = &novel[pi];
        let mut alt_contigs = Vec::with_capacity(group_alts[g].len());
        let mut min_ident = 1.0f64;
        let mut overlap_sum = 0usize;
        let mut class = NovelAlleleClass::Contained;

        // 组内按输入顺序输出，保证确定性。
        let mut members = group_alts[g].clone();
        members.sort_unstable();
        for mi in members {
            let key = if pi < mi {
                (pi as u32, mi as u32)
            } else {
                (mi as u32, pi as u32)
            };
            let Some(metric) = metric_cache.get(&key).copied().flatten() else {
                // 理论上不会发生：分配时已经复验过。
                continue;
            };
            let mp = &novel[mi];
            if !(contigs[mp.contig].seq.len() < contigs[pp.contig].seq.len() && metric.b_contained)
            {
                class = NovelAlleleClass::Allelic;
            }
            min_ident = min_ident.min(metric.identity);
            overlap_sum += metric.overlap_bp;
            let mut m = mp.clone();
            m.allele = Some(NovelAlleleMember {
                group: 0,
                primary_contig: Some(pp.contig),
                identity: metric.identity,
                overlap_bp: metric.overlap_bp,
                offset: metric.offset,
                reverse: metric.reverse,
            });
            alt.push(m);
            alt_contigs.push(mp.contig);
        }
        if alt_contigs.is_empty() {
            continue;
        }
        let group = NovelAlleleGroup {
            id: 0,
            primary_contig: pp.contig,
            alt_contigs,
            identity: min_ident,
            overlap_bp: overlap_sum,
            class,
        };
        new_groups.push((pi, group));
    }

    // 组号按 primary 的输入顺序分配；alt 也按组号/输入顺序输出。
    new_groups.sort_by_key(|(pi, _)| *pi);
    let mut groups: Vec<NovelAlleleGroup> = Vec::with_capacity(new_groups.len());
    for (i, (pi, mut group)) in new_groups.into_iter().enumerate() {
        group.id = i + 1;
        let slot = primary_slot[pi];
        primary[slot].allele = Some(NovelAlleleMember {
            group: group.id,
            primary_contig: None,
            identity: 1.0,
            overlap_bp: contigs[group.primary_contig].seq.len(),
            offset: 0,
            reverse: false,
        });
        groups.push(group);
    }
    for m in &mut alt {
        if let Some(a) = &mut m.allele {
            // 组号已按 primary 输入顺序重排；通过 primary contig 反查。
            let id = groups
                .iter()
                .find(|g| Some(g.primary_contig) == a.primary_contig)
                .map(|g| g.id)
                .unwrap_or(0);
            a.group = id;
        }
    }
    alt.sort_by(|a, b| {
        let ga = a.allele.as_ref().map(|x| x.group).unwrap_or(usize::MAX);
        let gb = b.allele.as_ref().map(|x| x.group).unwrap_or(usize::MAX);
        ga.cmp(&gb).then_with(|| a.contig.cmp(&b.contig))
    });

    let stats = NovelAlleleStats {
        groups: groups.len(),
        alt_contigs: alt.len(),
        alt_bp: alt.iter().map(|x| contigs[x.contig].seq.len() as u64).sum(),
    };
    NovelAlleleResult {
        primary,
        alt,
        groups,
        stats,
    }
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

    fn unitig(seq: Vec<u8>, cov: f64) -> Unitig {
        Unitig {
            n_kmers: seq.len().saturating_sub(24),
            seq,
            cov_min: 5,
            cov_mean: cov,
            cov_max: 12,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    fn novel(contig: usize) -> NovelPlacement {
        NovelPlacement {
            contig,
            region: None,
            start: 0,
            flip: false,
            links: 0,
            source: PlacementSource::Orf,
            orf_aa: 300,
            allele: None,
        }
    }

    const OTHER: [u8; 4] = [b'C', b'G', b'T', b'A'];

    fn mutate(seq: &mut [u8], pos: usize) {
        seq[pos] = OTHER[b"ACGT".iter().position(|&b| b == seq[pos]).unwrap()];
    }

    #[test]
    fn groups_allele_and_contained_fragment() {
        let a = rand_seq(1200, 7);
        let mut b = a.clone();
        mutate(&mut b, 500);
        mutate(&mut b, 900);
        let c = a[300..800].to_vec();
        let d = rand_seq(1200, 99);
        let contigs = vec![
            unitig(a, 7.0),
            unitig(b, 8.0),
            unitig(c, 7.5),
            unitig(d, 7.5),
        ];
        let novel = vec![novel(0), novel(1), novel(2), novel(3)];
        let p = NovelAlleleParams {
            coverage_peak: 15.0,
            ..NovelAlleleParams::default()
        };
        let res = group_novel_alleles(&contigs, &novel, &p);
        assert_eq!(res.groups.len(), 1, "{:?}", res.stats);
        assert_eq!(res.alt.len(), 2, "{:?}", res.stats);
        assert_eq!(res.primary.len(), 2);
        // 同长度时覆盖度更高的 contig 1 被选为 primary。
        assert!(res.primary.iter().any(|n| n.contig == 1));
        assert!(res.primary.iter().any(|n| n.contig == 3));
        let g = &res.groups[0];
        assert_eq!(g.primary_contig, 1);
        assert_eq!(g.id, 1);
        let mut alts: Vec<usize> = res.alt.iter().map(|n| n.contig).collect();
        alts.sort_unstable();
        assert_eq!(alts, vec![0, 2]);
        for n in &res.alt {
            let a = n.allele.as_ref().unwrap();
            assert_eq!(a.group, 1);
            assert_eq!(a.primary_contig, Some(1));
            assert!(a.identity > 0.99);
        }
    }

    #[test]
    fn groups_reverse_complement_allele() {
        let a = rand_seq(1000, 11);
        let b: Vec<u8> = a.iter().rev().map(|&x| comp(x)).collect();
        let contigs = vec![unitig(a, 7.5), unitig(b, 7.5)];
        let novel = vec![novel(0), novel(1)];
        let p = NovelAlleleParams {
            coverage_peak: 15.0,
            ..NovelAlleleParams::default()
        };
        let res = group_novel_alleles(&contigs, &novel, &p);
        assert_eq!(res.groups.len(), 1, "{:?}", res.stats);
        let a = res.alt[0].allele.as_ref().unwrap();
        assert!(a.reverse);
        assert!(a.identity > 0.99);
    }

    #[test]
    fn divergent_sequence_is_not_grouped() {
        let a = rand_seq(1000, 13);
        let mut b = a.clone();
        for i in (0..1000).step_by(5) {
            mutate(&mut b, i);
        }
        let contigs = vec![unitig(a, 7.5), unitig(b, 7.5)];
        let novel = vec![novel(0), novel(1)];
        let p = NovelAlleleParams {
            coverage_peak: 15.0,
            ..NovelAlleleParams::default()
        };
        let res = group_novel_alleles(&contigs, &novel, &p);
        assert!(res.groups.is_empty(), "{:?}", res.stats);
        assert_eq!(res.primary.len(), 2);
        assert!(res.alt.is_empty());
    }

    #[test]
    fn full_depth_pair_is_not_grouped() {
        let a = rand_seq(1000, 17);
        let mut b = a.clone();
        mutate(&mut b, 400);
        let contigs = vec![unitig(a, 15.0), unitig(b, 14.0)];
        let novel = vec![novel(0), novel(1)];
        let p = NovelAlleleParams {
            coverage_peak: 15.0,
            ..NovelAlleleParams::default()
        };
        let res = group_novel_alleles(&contigs, &novel, &p);
        assert!(res.groups.is_empty(), "{:?}", res.stats);
        assert_eq!(res.primary.len(), 2);
    }
}

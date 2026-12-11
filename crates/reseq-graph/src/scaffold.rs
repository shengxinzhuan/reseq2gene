//! PE scaffolding（P2）：把清理后的 contigs 按双端读段连接成 scaffolds。
//!
//! 流程：
//! 1. 对 contig 建"全局唯一 k-mer"索引（canonical 键 → 位置/朝向）；
//! 2. 每条 read 用唯一 k-mer 锚定，再整条比对（≤max_mismatch）确定
//!    (contig, start, strand)；同一 contig 内、方向相对的 read pair 用来
//!    估计 insert 分布（均值/标准差/中位数）；
//! 3. 跨 contig 的 read pair 产生有向链接 `(c1,flip1) → (c2,flip2)`，
//!    记录 offset 统计；`gap = insert_mean - mean(offset)`；
//! 4. 过滤：支持数、gap 范围、两端"最佳链接 ≥ 2×次佳"（拒绝重复区歧义）；
//! 5. 贪心选链（每端最多一进一出、方向一致、无环）→ 路径 → 带 N 的 scaffold。
//!
//! 说明：链方向由 R1→R2 决定（FR/RF 文库都成立，RF 只导致整体反向）。
//! 短于读长的 contig 无法整条映射，不参与连接（直接作为单 contig scaffold）。

use std::path::PathBuf;

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use reseq_common::error::CommonError;
use reseq_common::fastq::FastqReader;
use reseq_common::io_util::open_maybe_gz;
use reseq_kmer::kmer;

use crate::ukindex::UniqueIndex;

use crate::builder::revcomp_seq;
use crate::types::Unitig;

#[derive(Debug, Clone)]
pub struct ScaffoldParams {
    pub k: usize,
    /// 链接最少支持读对数。
    pub min_support: u32,
    /// 允许的最大正间隙（None = 由 insert 分布推导）。
    pub max_gap: Option<i64>,
    /// 允许的最大重叠（负间隙）长度。
    pub max_overlap: i64,
    /// 用户指定 insert（None = 自动估计）。
    pub insert_mean: Option<f64>,
    pub insert_sd: Option<f64>,
    /// 整条 read 比对允许的错配数。
    pub max_mismatch: usize,
    /// insert 直方图上限。
    pub max_insert: u32,
    pub batch_size: usize,
}

impl ScaffoldParams {
    pub fn defaults(k: usize) -> Self {
        ScaffoldParams {
            k,
            min_support: 3,
            max_gap: None,
            max_overlap: 1000,
            insert_mean: None,
            insert_sd: None,
            max_mismatch: 4,
            max_insert: 100_000,
            batch_size: 4096,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ScaffoldPiece {
    pub contig: usize,
    pub start: i64,
    pub len: usize,
    pub flip: bool,
    pub gap_before: i64,
}

#[derive(Debug, Clone)]
pub struct Scaffold {
    pub seq: Vec<u8>,
    pub pieces: Vec<ScaffoldPiece>,
    pub support: u32,
}

#[derive(Debug, Clone, Default)]
pub struct ScaffoldStats {
    pub insert_mean: f64,
    pub insert_sd: f64,
    pub insert_samples: u64,
    pub insert_auto: bool,
    pub links_seen: usize,
    pub links_used: usize,
    pub placed_contigs: usize,
    pub gap_bases: u64,
    pub native_gaps: usize,
}

/// 一条被采纳的 PE 链接（供参考引导提取做邻居招募）。
#[derive(Debug, Clone, Copy)]
pub struct ScaffoldLink {
    pub c1: usize,
    pub flip1: bool,
    pub c2: usize,
    pub flip2: bool,
    pub gap: i64,
    pub support: u32,
}

#[derive(Debug, Clone)]
pub struct ScaffoldResult {
    pub scaffolds: Vec<Scaffold>,
    pub stats: ScaffoldStats,
    pub links: Vec<ScaffoldLink>,
}

// ---------------------------------------------------------------------------
// 读段 → contig 映射
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct ReadPlace {
    contig: u32,
    start: i64,
    strand_plus: bool,
}

struct ContigIndex {
    k: usize,
    /// canonical k-mer → 打包 (contig id | pos<<32 | rev<<63)
    locs: UniqueIndex,
}

const ID_MASK: u64 = 0x7fff_ffff;
const POS_MASK: u64 = 0x7fff_ffff;

fn pack_loc(ci: u32, pos: u32, rev: bool) -> u64 {
    (ci as u64 & ID_MASK) | ((pos as u64 & POS_MASK) << 32) | ((rev as u64) << 63)
}

fn unpack_loc(v: u64) -> (u32, u32, bool) {
    (
        (v & ID_MASK) as u32,
        ((v >> 32) & POS_MASK) as u32,
        (v >> 63) != 0,
    )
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

impl ContigIndex {
    fn build(contigs: &[Unitig], k: usize) -> Self {
        let seqs: Vec<&[u8]> = contigs.iter().map(|u| u.seq.as_slice()).collect();
        let locs = UniqueIndex::build(&seqs, k, |ci, pos, rev| {
            pack_loc(ci as u32, pos as u32, rev)
        });
        ContigIndex { k, locs }
    }

    /// 整条 read 映射；唯一 k-mer 锚定 + 全读错配校验。
    fn map_read(&self, read: &[u8], contigs: &[Unitig], max_mm: usize) -> Option<ReadPlace> {
        let l = read.len();
        let k = self.k;
        if l < k {
            return None;
        }
        let mut found: Option<ReadPlace> = None;
        kmer::for_each_kmer_pos(read, k, |i, canon, read_rev| {
            if found.is_some() {
                return;
            }
            let Some(packed) = self.locs.get(canon) else {
                return;
            };
            let (ci, pos, c_rev) = unpack_loc(packed);
            // 两个方向是否同为 canonical 决定 read 与 contig 是否同向
            let strand_plus = read_rev == c_rev;
            let start = if strand_plus {
                pos as i64 - i as i64
            } else {
                pos as i64 - (l - k - i) as i64
            };
            let u = &contigs[ci as usize];
            if start < 0 || start as usize + l > u.seq.len() {
                return;
            }
            let base = start as usize;
            let mut mm = 0usize;
            for j in 0..l {
                let rb = if strand_plus {
                    read[j]
                } else {
                    comp(read[l - 1 - j])
                };
                if rb != u.seq[base + j] {
                    mm += 1;
                    if mm > max_mm {
                        break;
                    }
                }
            }
            if mm <= max_mm {
                found = Some(ReadPlace {
                    contig: ci,
                    start,
                    strand_plus,
                });
            }
        });
        found
    }
}

// ---------------------------------------------------------------------------
// 链接聚合
// ---------------------------------------------------------------------------

type LinkKey = (u32, bool, u32, bool); // (c1, flip1, c2, flip2)
type LinkMap = FxHashMap<LinkKey, LinkAcc>;
type HistMap = FxHashMap<u32, u32>;

#[derive(Default, Clone, Copy)]
struct LinkAcc {
    count: u32,
    sum_offset: i64,
}

struct Collector<'a> {
    idx: ContigIndex,
    links: LinkMap,
    hist: HistMap,
    contigs: &'a [Unitig],
}

impl<'a> Collector<'a> {
    fn new(contigs: &'a [Unitig], k: usize) -> Self {
        Collector {
            idx: ContigIndex::build(contigs, k),
            links: LinkMap::default(),
            hist: HistMap::default(),
            contigs,
        }
    }

    fn process_batch<A, B>(&mut self, batch: &[(A, B)], p: &ScaffoldParams)
    where
        A: AsRef<[u8]> + Sync,
        B: AsRef<[u8]> + Sync,
    {
        if batch.is_empty() {
            return;
        }
        let idx = &self.idx;
        let contigs = self.contigs;
        let (links, hist) = batch
            .par_iter()
            .fold(
                || (LinkMap::default(), HistMap::default()),
                |(mut links, mut hist), (r1, r2)| {
                    collect_pair(
                        idx,
                        contigs,
                        r1.as_ref(),
                        r2.as_ref(),
                        p,
                        &mut links,
                        &mut hist,
                    );
                    (links, hist)
                },
            )
            .reduce(
                || (LinkMap::default(), HistMap::default()),
                |(mut la, mut ha), (lb, hb)| {
                    merge_links(&mut la, &lb);
                    merge_hist(&mut ha, &hb);
                    (la, ha)
                },
            );
        merge_links(&mut self.links, &links);
        merge_hist(&mut self.hist, &hist);
    }
}

fn merge_links(dst: &mut LinkMap, src: &LinkMap) {
    for (k, v) in src {
        let e = dst.entry(*k).or_default();
        e.count = e.count.saturating_add(v.count);
        e.sum_offset += v.sum_offset;
    }
}

fn merge_hist(dst: &mut HistMap, src: &HistMap) {
    for (k, v) in src {
        *dst.entry(*k).or_insert(0) += v;
    }
}

fn collect_pair(
    idx: &ContigIndex,
    contigs: &[Unitig],
    r1: &[u8],
    r2: &[u8],
    p: &ScaffoldParams,
    links: &mut LinkMap,
    hist: &mut HistMap,
) {
    let (Some(a), Some(b)) = (
        idx.map_read(r1, contigs, p.max_mismatch),
        idx.map_read(r2, contigs, p.max_mismatch),
    ) else {
        return;
    };
    let l1 = r1.len() as i64;
    let l2 = r2.len() as i64;

    if a.contig == b.contig {
        // 仅统计"相向"（FR/RF 两端相对）的 pair 的 insert
        let inward = (a.strand_plus && !b.strand_plus && a.start <= b.start)
            || (!a.strand_plus && b.strand_plus && b.start <= a.start);
        if !inward {
            return;
        }
        let ins = if a.strand_plus {
            b.start - a.start + l2
        } else {
            a.start - b.start + l1
        };
        if ins > 0 && ins <= p.max_insert as i64 {
            *hist.entry(ins as u32).or_insert(0) += 1;
        }
        return;
    }

    // 跨 contig：contig 自身朝向任意，用 flip 选择让两读在 scaffold 中相向
    let flip1 = !a.strand_plus; // 让 R1 在 scaffold 里为 +
    let flip2 = b.strand_plus; // 让 R2 在 scaffold 里为 -
    let len1 = contigs[a.contig as usize].seq.len() as i64;
    let len2 = contigs[b.contig as usize].seq.len() as i64;
    let s1f = if flip1 { len1 - a.start - l1 } else { a.start };
    let p2f = if flip2 { len2 - b.start - l2 } else { b.start };
    let offset = len1 + p2f + l2 - s1f;
    let e = links.entry((a.contig, flip1, b.contig, flip2)).or_default();
    e.count = e.count.saturating_add(1);
    e.sum_offset += offset;
}

// ---------------------------------------------------------------------------
// 选链 + 生成 scaffold
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Edge {
    u: usize,
    v: usize,
    gap: i64,
    count: u32,
}

fn estimate_insert(hist: &HistMap, p: &ScaffoldParams) -> (f64, f64, u64, bool) {
    let total: u64 = hist.values().map(|&v| v as u64).sum();
    if let Some(m) = p.insert_mean {
        return (m, p.insert_sd.unwrap_or(50.0), total, false);
    }
    if total < 50 {
        return (300.0, 50.0, total, false);
    }
    let mut keys: Vec<u32> = hist.keys().copied().collect();
    keys.sort_unstable();
    let mut mean = 0.0f64;
    for &x in &keys {
        mean += x as f64 * hist[&x] as f64;
    }
    mean /= total as f64;
    let mut var = 0.0f64;
    for &x in &keys {
        let d = x as f64 - mean;
        var += d * d * hist[&x] as f64;
    }
    (mean, (var / total as f64).sqrt(), total, true)
}

fn finalize(
    contigs: &[Unitig],
    links: &LinkMap,
    hist: &HistMap,
    p: &ScaffoldParams,
) -> ScaffoldResult {
    let n = contigs.len();
    let mut stats = ScaffoldStats {
        links_seen: links.len(),
        ..Default::default()
    };
    if n == 0 {
        return ScaffoldResult {
            scaffolds: Vec::new(),
            stats,
            links: Vec::new(),
        };
    }

    let (insert_mean, insert_sd, samples, auto) = estimate_insert(hist, p);
    stats.insert_mean = insert_mean;
    stats.insert_sd = insert_sd;
    stats.insert_samples = samples;
    stats.insert_auto = auto;
    let max_gap = p
        .max_gap
        .unwrap_or_else(|| ((insert_mean * 1.5 + 4.0 * insert_sd).round() as i64).max(1000));

    // 候选边：支持数 + gap 范围
    let mut cands: Vec<Edge> = Vec::new();
    for (&(c1, f1, c2, f2), acc) in links {
        if acc.count < p.min_support {
            continue;
        }
        let mean_offset = acc.sum_offset as f64 / acc.count as f64;
        let gap = (insert_mean - mean_offset).round() as i64;
        if gap > max_gap || gap < -p.max_overlap {
            continue;
        }
        cands.push(Edge {
            u: c1 as usize * 2 + f1 as usize,
            v: c2 as usize * 2 + f2 as usize,
            gap,
            count: acc.count,
        });
    }

    // 歧义过滤：每个朝向节点的最佳出/入链接须 ≥ 2× 次佳
    let mut out_all: FxHashMap<usize, Vec<(u32, usize)>> = FxHashMap::default();
    let mut in_all: FxHashMap<usize, Vec<(u32, usize)>> = FxHashMap::default();
    for (i, e) in cands.iter().enumerate() {
        out_all.entry(e.u).or_default().push((e.count, i));
        in_all.entry(e.v).or_default().push((e.count, i));
    }
    let unique = |m: &FxHashMap<usize, Vec<(u32, usize)>>| -> Vec<bool> {
        let mut ok = vec![false; cands.len()];
        for list in m.values() {
            let mut best = 0u32;
            let mut second = 0u32;
            let mut best_i = usize::MAX;
            for &(c, i) in list {
                if c > best {
                    second = best;
                    best = c;
                    best_i = i;
                } else if c > second {
                    second = c;
                }
            }
            if best_i != usize::MAX && best >= 2 * second {
                ok[best_i] = true;
            }
        }
        ok
    };
    let out_uniq = unique(&out_all);
    let in_uniq = unique(&in_all);
    cands = cands
        .into_iter()
        .enumerate()
        .filter(|(i, _)| out_uniq[*i] && in_uniq[*i])
        .map(|(_, e)| e)
        .collect();
    cands.sort_unstable_by_key(|e| std::cmp::Reverse(e.count));

    // 贪心选链
    let mut next_edge: Vec<Option<usize>> = vec![None; n * 2];
    let mut prev_edge: Vec<Option<usize>> = vec![None; n * 2];
    let mut orient: Vec<Option<bool>> = vec![None; n];
    let mut accepted: Vec<Edge> = Vec::new();
    for e in cands {
        if next_edge[e.u].is_some() || prev_edge[e.v].is_some() {
            continue;
        }
        let o1 = e.u % 2 == 1;
        let o2 = e.v % 2 == 1;
        if orient[e.u / 2].is_some_and(|o| o != o1) || orient[e.v / 2].is_some_and(|o| o != o2) {
            continue;
        }
        // 成环检查：沿已接受的出边从 v 能否回到 u
        let mut x = e.v;
        let mut cyc = false;
        for _ in 0..=accepted.len() {
            match next_edge[x] {
                Some(i) => {
                    x = accepted[i].v;
                    if x == e.u {
                        cyc = true;
                        break;
                    }
                }
                None => break,
            }
        }
        if cyc {
            continue;
        }
        let idx = accepted.len();
        next_edge[e.u] = Some(idx);
        prev_edge[e.v] = Some(idx);
        orient[e.u / 2] = Some(o1);
        orient[e.v / 2] = Some(o2);
        accepted.push(e);
    }
    stats.links_used = accepted.len();

    // 路径提取（无入边起点 + 环处理）
    let mut visited = vec![false; n * 2];
    let mut paths: Vec<(Vec<usize>, Vec<i64>, u32)> = Vec::new();
    for s in 0..n * 2 {
        if visited[s] || prev_edge[s].is_some() || next_edge[s].is_none() {
            continue;
        }
        let mut nodes = vec![s];
        let mut gaps: Vec<i64> = Vec::new();
        let mut sup = 0u32;
        visited[s] = true;
        let mut x = s;
        while let Some(i) = next_edge[x] {
            let e = accepted[i];
            gaps.push(e.gap);
            sup = sup.saturating_add(e.count);
            x = e.v;
            if visited[x] {
                break;
            }
            nodes.push(x);
            visited[x] = true;
        }
        if nodes.len() > 1 {
            paths.push((nodes, gaps, sup));
        }
    }
    // 剩余未访问节点：环，断在支持度最低的边
    for s in 0..n * 2 {
        if visited[s] || next_edge[s].is_none() {
            continue;
        }
        let mut cyc_nodes: Vec<usize> = Vec::new();
        let mut x = s;
        while !visited[x] {
            visited[x] = true;
            cyc_nodes.push(x);
            match next_edge[x] {
                Some(i) => x = accepted[i].v,
                None => break,
            }
        }
        if cyc_nodes.len() < 2 {
            continue;
        }
        let mut min_i = 0usize;
        let mut min_c = u32::MAX;
        for (i, &nd) in cyc_nodes.iter().enumerate() {
            let ei = next_edge[nd].unwrap();
            if accepted[ei].count < min_c {
                min_c = accepted[ei].count;
                min_i = i;
            }
        }
        let start = (min_i + 1) % cyc_nodes.len();
        let order: Vec<usize> = (0..cyc_nodes.len())
            .map(|k| cyc_nodes[(start + k) % cyc_nodes.len()])
            .collect();
        let mut gaps = Vec::with_capacity(order.len() - 1);
        let mut sup = 0u32;
        for k in 0..order.len() - 1 {
            let ei = next_edge[order[k]].unwrap();
            gaps.push(accepted[ei].gap);
            sup = sup.saturating_add(accepted[ei].count);
        }
        paths.push((order, gaps, sup));
    }

    // 冲突消解：路径按 片段数/支持度/总长 降序，contig 只归属一条路径
    let path_len = |nodes: &[usize]| -> u64 {
        nodes
            .iter()
            .map(|&nd| contigs[nd / 2].seq.len() as u64)
            .sum()
    };
    paths.sort_unstable_by(|a, b| {
        (b.0.len(), b.2, path_len(&b.0)).cmp(&(a.0.len(), a.2, path_len(&a.0)))
    });
    let mut used = vec![false; n];
    let mut kept: Vec<(Vec<usize>, Vec<i64>, u32)> = Vec::new();
    for path in paths {
        if path.0.iter().any(|&nd| used[nd / 2]) {
            continue;
        }
        for &nd in &path.0 {
            used[nd / 2] = true;
        }
        kept.push(path);
    }

    let mut scaffolds: Vec<Scaffold> = Vec::new();
    for (nodes, gaps, sup) in kept {
        scaffolds.push(build_scaffold(contigs, &nodes, &gaps, sup, &mut stats));
    }
    // 未连接 contig → 单片段 scaffold
    for (c, u) in contigs.iter().enumerate() {
        if used[c] {
            continue;
        }
        let mut seq = u.seq.clone();
        seq.make_ascii_uppercase();
        scaffolds.push(Scaffold {
            seq,
            pieces: vec![ScaffoldPiece {
                contig: c,
                start: 0,
                len: u.seq.len(),
                flip: false,
                gap_before: 0,
            }],
            support: 0,
        });
    }

    stats.placed_contigs = used.iter().filter(|&&x| x).count();
    scaffolds.sort_unstable_by_key(|s| std::cmp::Reverse(s.seq.len()));
    let links_out: Vec<ScaffoldLink> = accepted
        .iter()
        .map(|e| ScaffoldLink {
            c1: e.u / 2,
            flip1: e.u % 2 == 1,
            c2: e.v / 2,
            flip2: e.v % 2 == 1,
            gap: e.gap,
            support: e.count,
        })
        .collect();
    ScaffoldResult {
        scaffolds,
        stats,
        links: links_out,
    }
}

fn oriented_seq(seq: &[u8], flip: bool) -> Vec<u8> {
    if flip {
        revcomp_seq(seq)
    } else {
        seq.to_vec()
    }
}

fn build_scaffold(
    contigs: &[Unitig],
    nodes: &[usize],
    gaps: &[i64],
    support: u32,
    stats: &mut ScaffoldStats,
) -> Scaffold {
    let mut pieces: Vec<ScaffoldPiece> = Vec::with_capacity(nodes.len());
    let mut seqs: Vec<Vec<u8>> = Vec::with_capacity(nodes.len());
    let first = nodes[0];
    let first_flip = first % 2 == 1;
    let mut s0 = oriented_seq(&contigs[first / 2].seq, first_flip);
    s0.make_ascii_uppercase();
    let len0 = s0.len();
    seqs.push(s0);
    pieces.push(ScaffoldPiece {
        contig: first / 2,
        start: 0,
        len: len0,
        flip: first_flip,
        gap_before: 0,
    });
    let mut pos = len0 as i64;

    for i in 1..nodes.len() {
        let nd = nodes[i];
        let c = nd / 2;
        let flip = nd % 2 == 1;
        let prev_len = pieces[i - 1].len as i64;
        let mut g = gaps[i - 1];
        // 防止重叠超过前一片段
        if g < -prev_len + 1 {
            g = -prev_len + 1;
        }
        // 允许的负 gap 若造成起点不前移，则改为紧邻
        let mut start = pieces[i - 1].start + prev_len + g;
        if start <= pieces[i - 1].start {
            g = 0;
            start = pieces[i - 1].start + prev_len;
        }
        let s = oriented_seq(&contigs[c].seq, flip);
        let mut s = s;
        s.make_ascii_uppercase();
        pieces.push(ScaffoldPiece {
            contig: c,
            start,
            len: s.len(),
            flip,
            gap_before: g,
        });
        if g > 0 {
            stats.native_gaps += 1;
        }
        seqs.push(s);
        pos = start + pieces[i].len as i64;
    }
    let _ = pos;

    // 拼接：正 gap 填 N；负 gap 校验重叠，匹配则去重，否则保守插 1 个 N
    let mut out: Vec<u8> =
        Vec::with_capacity(pieces.last().map_or(0, |p| p.start as usize + p.len));
    out.extend_from_slice(&seqs[0]);
    let mut covered_end = seqs[0].len() as i64;
    for i in 1..pieces.len() {
        let piece = &pieces[i];
        let gap = piece.start - covered_end;
        let s = &seqs[i];
        if gap >= 0 {
            if gap > 0 {
                out.extend(std::iter::repeat_n(b'N', gap as usize));
                stats.gap_bases += gap as u64;
            }
            out.extend_from_slice(s);
            covered_end = piece.start + s.len() as i64;
        } else {
            let ov = (-gap) as usize;
            let ov2 = ov.min(s.len()).min(out.len());
            if ov2 > 0 && out[out.len() - ov2..] == s[..ov2] {
                out.extend_from_slice(&s[ov2..]);
                covered_end = piece.start + s.len() as i64;
            } else {
                out.push(b'N');
                stats.gap_bases += 1;
                out.extend_from_slice(s);
                covered_end = piece.start + s.len() as i64 + 1;
            }
        }
    }

    Scaffold {
        seq: out,
        pieces,
        support,
    }
}

// ---------------------------------------------------------------------------
// 入口：文件流式读取
// ---------------------------------------------------------------------------

pub fn scaffold_contigs(
    contigs: &[Unitig],
    left_paths: &[PathBuf],
    right_paths: &[PathBuf],
    p: &ScaffoldParams,
) -> Result<ScaffoldResult, CommonError> {
    if left_paths.len() != right_paths.len() {
        return Err(CommonError::Param(
            "scaffolding: --left 与 --right 文件数不一致".into(),
        ));
    }
    if contigs.is_empty() {
        return Ok(ScaffoldResult {
            scaffolds: Vec::new(),
            stats: ScaffoldStats::default(),
            links: Vec::new(),
        });
    }
    let mut col = Collector::new(contigs, p.k);
    let bs = p.batch_size.max(1);
    let mut batch: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(bs);

    for (lp, rp) in left_paths.iter().zip(right_paths.iter()) {
        let mut lr = FastqReader::new(open_maybe_gz(lp)?);
        let mut rr = FastqReader::new(open_maybe_gz(rp)?);
        loop {
            let a = lr.next_record()?;
            let b = rr.next_record()?;
            match (a, b) {
                (None, None) => break,
                (Some(_), None) | (None, Some(_)) => {
                    return Err(CommonError::Param(format!(
                        "scaffolding: PE 文件不同步: {} / {}",
                        lp.display(),
                        rp.display()
                    )));
                }
                (Some(a), Some(b)) => {
                    let mut s1 = a.sequence.into_bytes();
                    let mut s2 = b.sequence.into_bytes();
                    s1.make_ascii_uppercase();
                    s2.make_ascii_uppercase();
                    batch.push((s1, s2));
                    if batch.len() >= bs {
                        col.process_batch(&batch, p);
                        batch.clear();
                    }
                }
            }
        }
    }
    if !batch.is_empty() {
        col.process_batch(&batch, p);
    }

    Ok(finalize(contigs, &col.links, &col.hist, p))
}

/// 内存 pair 入口（单测/小数据）。
pub fn scaffold_from_pairs<A, B>(
    contigs: &[Unitig],
    pairs: &[(A, B)],
    p: &ScaffoldParams,
) -> ScaffoldResult
where
    A: AsRef<[u8]> + Sync,
    B: AsRef<[u8]> + Sync,
{
    let mut col = Collector::new(contigs, p.k);
    for chunk in pairs.chunks(p.batch_size.max(1)) {
        col.process_batch(chunk, p);
    }
    finalize(contigs, &col.links, &col.hist, p)
}

/// 缓存 reads 分块入口：计数阶段已解码的读段对直接复用，不再读 FASTQ。
pub fn scaffold_from_pair_chunks<A, B>(
    contigs: &[Unitig],
    chunks: &[std::sync::Arc<Vec<(A, B)>>],
    p: &ScaffoldParams,
) -> ScaffoldResult
where
    A: AsRef<[u8]> + Sync,
    B: AsRef<[u8]> + Sync,
{
    let mut col = Collector::new(contigs, p.k);
    for ch in chunks {
        for sub in ch.chunks(p.batch_size.max(1)) {
            col.process_batch(sub, p);
        }
    }
    finalize(contigs, &col.links, &col.hist, p)
}

/// 流式缓存入口：按解析顺序喂 `ReadCache`（Ram 整块、Disk 顺序回读）。
/// 批边界不影响结果（scaffold 统计为累加器；`--contigs` 复分析字节一致
/// 测试锁定该性质），产物与 chunks 入口恒等。
pub fn scaffold_from_pair_source(
    contigs: &[Unitig],
    cache: &reseq_kmer::counter::ReadCache,
    p: &ScaffoldParams,
) -> ScaffoldResult {
    let mut col = Collector::new(contigs, p.k);
    cache.for_each_batch(p.batch_size.max(1), |sub| {
        col.process_batch(sub, p);
    });
    finalize(contigs, &col.links, &col.hist, p)
}

// ---------------------------------------------------------------------------
// 测试
// ---------------------------------------------------------------------------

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

    fn mk(seq: Vec<u8>) -> Unitig {
        Unitig {
            seq,
            cov_min: 10,
            cov_mean: 10.0,
            cov_max: 10,
            n_kmers: 0,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    #[test]
    fn map_read_both_strands() {
        let seq = rand_seq(500, 1);
        let contigs = vec![mk(seq.clone())];
        let idx = ContigIndex::build(&contigs, 15);
        let read = seq[100..160].to_vec();
        let a = idx.map_read(&read, &contigs, 2).unwrap();
        assert_eq!(a.contig, 0);
        assert_eq!(a.start, 100);
        assert!(a.strand_plus);

        let rc = revcomp_seq(&read);
        let b = idx.map_read(&rc, &contigs, 2).unwrap();
        assert_eq!(b.contig, 0);
        assert_eq!(b.start, 100);
        assert!(!b.strand_plus);
    }

    #[test]
    fn map_read_tolerates_errors() {
        let seq = rand_seq(500, 2);
        let contigs = vec![mk(seq.clone())];
        let idx = ContigIndex::build(&contigs, 15);
        let mut read = seq[200..260].to_vec();
        read[10] = if read[10] == b'A' { b'C' } else { b'A' };
        read[40] = if read[40] == b'G' { b'T' } else { b'G' };
        let a = idx.map_read(&read, &contigs, 3).unwrap();
        assert_eq!(a.start, 200);
        assert!(a.strand_plus);
    }

    /// 3 kb 基因组断成两 contig（真间隙 200 bp），insert 500 / read 100。
    #[test]
    fn scaffold_bridges_known_gap() {
        let genome = rand_seq(3000, 3);
        let contigs = vec![mk(genome[..1200].to_vec()), mk(genome[1400..].to_vec())];
        let insert = 500usize;
        let rl = 100usize;
        let mut pairs = Vec::new();
        let mut s = 0usize;
        while s + insert <= genome.len() {
            let r1 = genome[s..s + rl].to_vec();
            let r2 = revcomp_seq(&genome[s + insert - rl..s + insert]);
            pairs.push((r1, r2));
            s += 10;
        }
        let mut p = ScaffoldParams::defaults(15);
        p.min_support = 2;
        p.insert_mean = Some(insert as f64);
        p.insert_sd = Some(0.0);
        let res = scaffold_from_pairs(&contigs, &pairs, &p);
        assert_eq!(res.scaffolds.len(), 1, "两 contig 应连成一条 scaffold");
        let sc = &res.scaffolds[0];
        assert_eq!(sc.pieces.len(), 2);
        assert_eq!(sc.pieces[0].contig, 0);
        assert_eq!(sc.pieces[1].contig, 1);
        let gap_err = (sc.pieces[1].start - 1400).abs();
        assert!(
            gap_err <= 5,
            "gap 估计误差过大: start={}",
            sc.pieces[1].start
        );
        assert_eq!(sc.seq.len(), 3000);
        let n_count = sc.seq.iter().filter(|&&b| b == b'N').count();
        assert!((195..=205).contains(&n_count), "N 数={n_count}");
        // 非 N 部分与参考一致
        for (i, &b) in sc.seq.iter().enumerate() {
            if b != b'N' {
                assert_eq!(b, genome[i], "位置 {i}");
            }
        }
    }

    /// 第二 contig 以反向互补形式存放，仍应正确连接。
    #[test]
    fn scaffold_handles_reversed_contig() {
        let genome = rand_seq(3000, 4);
        let contigs = vec![
            mk(genome[..1200].to_vec()),
            mk(revcomp_seq(&genome[1400..])),
        ];
        let insert = 500usize;
        let rl = 100usize;
        let mut pairs = Vec::new();
        let mut s = 0usize;
        while s + insert <= genome.len() {
            pairs.push((
                genome[s..s + rl].to_vec(),
                revcomp_seq(&genome[s + insert - rl..s + insert]),
            ));
            s += 10;
        }
        let mut p = ScaffoldParams::defaults(15);
        p.min_support = 2;
        p.insert_mean = Some(insert as f64);
        p.insert_sd = Some(0.0);
        let res = scaffold_from_pairs(&contigs, &pairs, &p);
        let sc = res.scaffolds.iter().max_by_key(|s| s.seq.len()).unwrap();
        assert_eq!(sc.pieces.len(), 2);
        assert!(sc.pieces[1].flip, "第二片段应被翻转到参考朝向");
        assert!((sc.pieces[1].start - 1400).abs() <= 5);
    }

    /// 两个 contig 都以反向互补形式存放：首个片段也必须被翻转。
    #[test]
    fn scaffold_handles_both_reversed() {
        let genome = rand_seq(3000, 5);
        let contigs = vec![
            mk(revcomp_seq(&genome[..1200])),
            mk(revcomp_seq(&genome[1400..])),
        ];
        let insert = 500usize;
        let rl = 100usize;
        let mut pairs = Vec::new();
        let mut s = 0usize;
        while s + insert <= genome.len() {
            pairs.push((
                genome[s..s + rl].to_vec(),
                revcomp_seq(&genome[s + insert - rl..s + insert]),
            ));
            s += 10;
        }
        let mut p = ScaffoldParams::defaults(15);
        p.min_support = 2;
        p.insert_mean = Some(insert as f64);
        p.insert_sd = Some(0.0);
        let res = scaffold_from_pairs(&contigs, &pairs, &p);
        let sc = res.scaffolds.iter().max_by_key(|s| s.seq.len()).unwrap();
        assert_eq!(sc.pieces.len(), 2);
        assert!(sc.pieces[0].flip && sc.pieces[1].flip);
        assert!((sc.pieces[1].start - 1400).abs() <= 5);
        // scaffold 序列应等于参考（N 处除外）
        for (i, &b) in sc.seq.iter().enumerate() {
            if b != b'N' {
                assert_eq!(b, genome[i], "位置 {i}");
            }
        }
    }
}

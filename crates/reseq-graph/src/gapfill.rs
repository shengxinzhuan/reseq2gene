//! 用 reads 共识填补 target region 中的 N 缺口（`--fill-gaps`）。
//!
//! 背景：杂合/重复会把 compacted de Bruijn 图切得很碎（实测数据 N50 仅
//! 49 bp）。unitig 投影后，基因体内仍会留下大量 N；但 150 bp reads 本身覆盖
//! 这些位置。本模块把 reads 按参考 region 的唯一 k-mer 锚定，做逐位 pileup，
//! 只在当前为 N 的位置填 consensus 碱基，不覆盖已经由 contig 投影得到的碱基。
//!
//! 关键约束：
//! - 只用 region 内部的唯一 k-mer 锚定；重复区/多拷贝无法唯一锚定的 read 跳过。
//! - 一条 read 必须有一个占绝对优势的 (region, 朝向, 起点) 簇，避免错位。
//! - 填洞门槛：深度 ≥ min_depth 且主碱基占比 ≥ min_frac；平票时优先参考碱基。
//! - 计数用原子数组，批次内并行；计数和与线程调度无关，结果确定。

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};

use rayon::prelude::*;

use reseq_common::error::CommonError;
use reseq_kmer::counter::{for_each_read, ReadCache, ReadPair};
use reseq_kmer::{kmer, SeqType};

use crate::target::{pack_loc, unpack_loc, RefRecord, TargetRegion};
use crate::ukindex::UniqueIndex;

const BATCH_PAIRS: usize = 8192;

/// 补洞 reads 的锚定序列来源。
///
/// - `Reference`：历史默认，索引参考 region 序列；平票优先参考碱基。参考
///   分歧大时 read 的 k-mer 可能对不上，且会引入参考偏好。
/// - `Target`：只用当前 target region 已投影的样本 contig 共识序列做锚定
///   （自锚定），不读参考碱基做平票；样本自身的 SNP/indel 不影响锚定，
///   也不存在把参考等位写回样本的风险。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AnchorSource {
    #[default]
    Reference,
    Target,
}

#[derive(Debug, Clone)]
pub struct GapFillParams {
    /// 锚定 k-mer 长度；0 表示由调用方替换为 target_seed_k。
    pub k: usize,
    /// 每隔多少个 k-mer 取一个锚点（降低查询量；150 bp read 用 4 足够）。
    pub stride: usize,
    /// 一条 read 至少需要的锚点数。
    pub min_anchors: usize,
    /// 同一 read 内起点聚类的坐标容差。
    pub cluster_tol: i64,
    /// 填洞最低深度。
    pub min_depth: u32,
    /// 主碱基最低占比；50/50 杂合位点也会被填（Reference 模式平票优先参考碱基）。
    pub min_frac: f64,
    /// 锚定序列来源（默认 Reference，保持旧行为）。
    pub anchor_source: AnchorSource,
    /// 仅 Target 模式有意义：自锚定无命中时是否回退参考 region 锚定（只借
    /// 参考坐标定位 reads，填的碱基仍只来自样本；不参与平票选择）。
    pub ref_fallback: bool,
}

impl Default for GapFillParams {
    fn default() -> Self {
        Self {
            k: 21,
            stride: 4,
            min_anchors: 3,
            cluster_tol: 8,
            min_depth: 3,
            min_frac: 0.5,
            anchor_source: AnchorSource::Reference,
            ref_fallback: false,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct GapFillStats {
    pub reads: u64,
    pub anchored_reads: u64,
    pub filled_positions: u64,
    pub regions_touched: usize,
}

/// 锚定 reads 在 region 坐标上的逐列碱基计数（4 × u8/位置：A,C,G,T，饱和
/// 255）。仅由 `--ploidy-read-ref` 触发收集，供 ploidy 参考等位 read 支持。
#[derive(Debug, Clone, Default)]
pub struct ReadColumnCounts {
    pub cols: Vec<Box<[u8]>>,
}

#[inline]
fn col_count_u8(a: &AtomicU32) -> u8 {
    a.load(Ordering::Relaxed).min(255) as u8
}

impl ReadColumnCounts {
    pub fn region_cols(&self, ri: usize) -> Option<&[u8]> {
        self.cols.get(ri).map(|b| &b[..])
    }
}

#[inline]
fn base_idx(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
fn base_of(i: usize) -> u8 {
    b"ACGT"[i]
}

/// 反向链上的 read 碱基需互补后才对应参考正链。
#[inline]
fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'N',
    }
}

struct RegionLocIndex {
    k: usize,
    locs: UniqueIndex,
    /// 自锚定模式下，目标序列锚不上的 read 回退到参考 region 序列锚定
    /// （只借参考坐标来定位 read，填的碱基仍只来自样本 reads；平票不读参考）。
    fallback: Option<UniqueIndex>,
}

fn build_ref_locs(refs: &[RefRecord], regions: &[TargetRegion], k: usize) -> UniqueIndex {
    let seqs: Vec<&[u8]> = regions
        .iter()
        .map(|r| {
            let seq = &refs[r.def.seqid_idx].seq;
            let s = r.def.start.max(0) as usize;
            let e = (r.def.end.max(0) as usize).min(seq.len());
            if e.saturating_sub(s) >= k {
                &seq[s..e]
            } else {
                &[]
            }
        })
        .collect();
    UniqueIndex::build(&seqs, k, |ri, pos, rev| {
        pack_loc(ri as u32, pos as u32, rev)
    })
}

impl RegionLocIndex {
    fn build(
        refs: &[RefRecord],
        regions: &[TargetRegion],
        k: usize,
        source: AnchorSource,
        ref_fallback: bool,
    ) -> Self {
        match source {
            AnchorSource::Reference => Self {
                k,
                locs: build_ref_locs(refs, regions, k),
                fallback: None,
            },
            AnchorSource::Target => {
                let seqs: Vec<&[u8]> = regions
                    .iter()
                    .map(|r| {
                        if r.seq.len() >= k {
                            r.seq.as_slice()
                        } else {
                            &[][..]
                        }
                    })
                    .collect();
                let locs = UniqueIndex::build(&seqs, k, |ri, pos, rev| {
                    pack_loc(ri as u32, pos as u32, rev)
                });
                let fallback = ref_fallback.then(|| build_ref_locs(refs, regions, k));
                Self { k, locs, fallback }
            }
        }
    }

    /// read → (region, 起点, 是否与参考同向)。要求一个明显占优的簇。
    fn anchor(
        &self,
        seq: &[u8],
        p: &GapFillParams,
        hits: &mut Vec<(u32, bool, i64)>,
    ) -> Option<(usize, i64, bool)> {
        if let Some(hit) = anchor_in(&self.locs, self.k, seq, p, hits) {
            return Some(hit);
        }
        self.fallback
            .as_ref()
            .and_then(|fb| anchor_in(fb, self.k, seq, p, hits))
    }
}

/// 在给定唯一 k-mer 索引上做 read 锚定；要求一个明显占优的簇。
fn anchor_in(
    locs: &UniqueIndex,
    k: usize,
    seq: &[u8],
    p: &GapFillParams,
    hits: &mut Vec<(u32, bool, i64)>,
) -> Option<(usize, i64, bool)> {
    let l = seq.len();
    if l < k {
        return None;
    }
    hits.clear();
    kmer::for_each_kmer_pos(seq, k, |off, canon, read_rev| {
        if off % p.stride != 0 {
            return;
        }
        let Some(packed) = locs.get(canon) else {
            return;
        };
        let (rid, pos, ref_rev) = unpack_loc(packed);
        let plus = read_rev == ref_rev;
        let start = if plus {
            pos as i64 - off as i64
        } else {
            pos as i64 - (l - k - off) as i64
        };
        hits.push((rid, plus, start));
    });
    if hits.len() < p.min_anchors {
        return None;
    }
    hits.sort_unstable();

    let mut best: Option<(usize, usize, i64, bool)> = None; // (count, region, median start, plus)
    let mut second = 0usize;
    let mut i = 0usize;
    while i < hits.len() {
        let (rid, plus, _) = hits[i];
        let mut j = i;
        while j < hits.len() && hits[j].0 == rid && hits[j].1 == plus {
            j += 1;
        }
        let mut s = i;
        while s < j {
            let mut e = s + 1;
            while e < j && hits[e].2 - hits[e - 1].2 <= p.cluster_tol {
                e += 1;
            }
            let count = e - s;
            let med = hits[s + (e - s) / 2].2;
            match best {
                Some((bc, _, _, _)) if count > bc => {
                    second = second.max(bc);
                    best = Some((count, rid as usize, med, plus));
                }
                Some(_) => second = second.max(count),
                None => best = Some((count, rid as usize, med, plus)),
            }
            s = e;
        }
        i = j;
    }
    let (count, rid, start, plus) = best?;
    if count < p.min_anchors {
        return None;
    }
    // 次优簇不能接近最优簇（避免重复/嵌合 read 被错误定位）。
    if second > 0 && count < 2 * second {
        return None;
    }
    // 至少 80% 的锚点落在同一个簇里（含 indel 的 read 会被拒绝）。
    if count * 5 < hits.len() * 4 {
        return None;
    }
    Some((rid, start, plus))
}

/// 把一条 read 的碱基累加到 region 的 N 位置上。返回是否成功锚定。
#[allow(clippy::too_many_arguments)]
fn count_read(
    index: &RegionLocIndex,
    regions: &[TargetRegion],
    counts: &[Box<[AtomicU32]>],
    col_counts: Option<&[Box<[AtomicU32]>]>,
    seq: &[u8],
    p: &GapFillParams,
    hits: &mut Vec<(u32, bool, i64)>,
) -> bool {
    let Some((rid, start, plus)) = index.anchor(seq, p, hits) else {
        return false;
    };
    let arr: &[AtomicU32] = counts.get(rid).map(|a| &a[..]).unwrap_or(&[]);
    let ccols: &[AtomicU32] = col_counts
        .and_then(|c| c.get(rid))
        .map(|a| &a[..])
        .unwrap_or(&[]);
    let has_arr = !arr.is_empty();
    let has_cols = !ccols.is_empty();
    if !has_arr && !has_cols {
        return false;
    }
    let r = &regions[rid];
    let rlen = r.seq.len() as i64;
    let l = seq.len() as i64;
    for (i, &b) in seq.iter().enumerate() {
        // 反向链 read 的碱基要先互补，才能与参考正链坐标上的计数对齐。
        let b = if plus { b } else { comp(b) };
        let Some(bi) = base_idx(b) else {
            continue;
        };
        let off = if plus {
            start + i as i64
        } else {
            start + (l - 1 - i as i64)
        };
        if off < 0 || off >= rlen {
            continue;
        }
        let off = off as usize;
        if has_cols {
            ccols[4 * off + bi].fetch_add(1, Ordering::Relaxed);
        }
        if !has_arr || r.seq[off] != b'N' {
            continue;
        }
        arr[4 * off + bi].fetch_add(1, Ordering::Relaxed);
    }
    has_arr
}

fn process_batch(
    batch: &[ReadPair],
    index: &RegionLocIndex,
    regions: &[TargetRegion],
    counts: &[Box<[AtomicU32]>],
    col_counts: Option<&[Box<[AtomicU32]>]>,
    p: &GapFillParams,
) -> (u64, u64) {
    let chunk = (batch.len() / rayon::current_num_threads().max(1)).max(256);
    batch
        .par_chunks(chunk)
        .map(|chunk| {
            let mut hits: Vec<(u32, bool, i64)> = Vec::with_capacity(64);
            let mut reads = 0u64;
            let mut anchored = 0u64;
            for (s1, s2) in chunk {
                for seq in [s1.as_slice(), s2.as_slice()] {
                    if seq.is_empty() {
                        continue;
                    }
                    reads += 1;
                    if count_read(index, regions, counts, col_counts, seq, p, &mut hits) {
                        anchored += 1;
                    }
                }
            }
            (reads, anchored)
        })
        .reduce(|| (0, 0), |a, b| (a.0 + b.0, a.1 + b.1))
}

/// 对 `regions[*].seq` 中的 N 位置做 reads 共识补洞，返回统计。
///
/// `regions` 的 `covered` 字段会同步更新（只增不减），调用方据此刷新
/// `TargetStats.covered_bp`。
pub fn fill_region_gaps(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    p: &GapFillParams,
) -> Result<GapFillStats, CommonError> {
    Ok(fill_region_gaps_impl(regions, refs, left, right, seq_type, p, false)?.0)
}

/// 同 [`fill_region_gaps`]，同时收集锚定 read 的逐列碱基计数（供 ploidy）。
pub fn fill_region_gaps_with_columns(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    p: &GapFillParams,
) -> Result<(GapFillStats, ReadColumnCounts), CommonError> {
    let (st, cols) = fill_region_gaps_impl(regions, refs, left, right, seq_type, p, true)?;
    Ok((st, cols.unwrap_or_default()))
}

fn fill_region_gaps_impl(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    p: &GapFillParams,
    collect_cols: bool,
) -> Result<(GapFillStats, Option<ReadColumnCounts>), CommonError> {
    if regions.is_empty() || left.is_empty() {
        return Ok((GapFillStats::default(), None));
    }
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BATCH_PAIRS);
    fill_region_gaps_with(
        regions,
        refs,
        |cb| {
            for_each_read(left, right, seq_type, |a, b| {
                batch.push((a.to_vec(), b.to_vec()));
                if batch.len() >= BATCH_PAIRS {
                    cb(&batch);
                    batch.clear();
                }
            })?;
            if !batch.is_empty() {
                cb(&batch);
            }
            Ok(())
        },
        p,
        collect_cols,
    )
}

/// 复用计数阶段缓存 reads 的补洞入口（Ram/Disk 统一流式），避免再次解压/解析 FASTQ。
pub fn fill_region_gaps_cached(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    p: &GapFillParams,
) -> Result<GapFillStats, CommonError> {
    Ok(fill_region_gaps_cached_impl(regions, refs, cache, p, false)?.0)
}

/// 同 [`fill_region_gaps_cached`]，同时收集锚定 read 的逐列碱基计数（供 ploidy）。
pub fn fill_region_gaps_cached_with_columns(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    p: &GapFillParams,
) -> Result<(GapFillStats, ReadColumnCounts), CommonError> {
    let (st, cols) = fill_region_gaps_cached_impl(regions, refs, cache, p, true)?;
    Ok((st, cols.unwrap_or_default()))
}

fn fill_region_gaps_cached_impl(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    p: &GapFillParams,
    collect_cols: bool,
) -> Result<(GapFillStats, Option<ReadColumnCounts>), CommonError> {
    if regions.is_empty() || cache.is_empty() {
        return Ok((GapFillStats::default(), None));
    }
    fill_region_gaps_with(
        regions,
        refs,
        |cb| {
            // 消费者为原子累加器，批边界无关
            cache.for_each_batch(BATCH_PAIRS, |b| cb(b));
            Ok(())
        },
        p,
        collect_cols,
    )
}

/// 连续 N 段（region 内坐标）：只对 N 位置建紧凑计数槽，避免为全 region
/// 长度分配 4×u32 原子数组与逐位决策扫描。`slot` 是该段首个 N 在紧凑数组
/// 里的槽号（每槽 4 个碱基计数）。
#[derive(Clone, Copy)]
struct NRun {
    start: usize,
    len: usize,
    slot: usize,
}

fn n_runs_for_seq(seq: &[u8]) -> Vec<NRun> {
    let mut runs = Vec::new();
    let mut slot = 0usize;
    let mut off = 0usize;
    let n = seq.len();
    while off < n {
        if seq[off] == b'N' {
            let s = off;
            while off < n && seq[off] == b'N' {
                off += 1;
            }
            let len = off - s;
            runs.push(NRun {
                start: s,
                len,
                slot,
            });
            slot += len;
        } else {
            off += 1;
        }
    }
    runs
}

/// `count_read` 的紧凑版：只在落入 N 段的位置累加计数（与旧实现把非 N
/// 位置计数后丢弃逐字节等价）；返回是否锚定（与旧实现同：所锚定 region
/// 无 N 时返回 false）。
#[allow(clippy::too_many_arguments)]
fn count_read_nruns(
    index: &RegionLocIndex,
    regions: &[TargetRegion],
    nruns: &[Vec<NRun>],
    counts: &[Box<[AtomicU32]>],
    seq: &[u8],
    p: &GapFillParams,
    hits: &mut Vec<(u32, bool, i64)>,
) -> bool {
    let Some((rid, start, plus)) = index.anchor(seq, p, hits) else {
        return false;
    };
    let Some(runs) = nruns.get(rid) else {
        return false;
    };
    let Some(arr) = counts.get(rid) else {
        return false;
    };
    if runs.is_empty() || arr.is_empty() {
        return false;
    }
    let r = &regions[rid];
    let rlen = r.seq.len() as i64;
    let l = seq.len() as i64;
    let lo = start.max(0);
    let hi = (start + l).min(rlen);
    if lo < hi {
        let mut k = runs.partition_point(|run| (run.start + run.len) as i64 <= lo);
        while k < runs.len() {
            let run = &runs[k];
            let a = run.start as i64;
            if a >= hi {
                break;
            }
            let b = (run.start + run.len) as i64;
            let ia = a.max(lo);
            let ib = b.min(hi);
            if ia < ib {
                for off in ia..ib {
                    let i = if plus {
                        off - start
                    } else {
                        start + l - 1 - off
                    };
                    if i < 0 || i as usize >= seq.len() {
                        continue;
                    }
                    let base = seq[i as usize];
                    let base = if plus { base } else { comp(base) };
                    let Some(bi) = base_idx(base) else {
                        continue;
                    };
                    let slot = run.slot + (off as usize - run.start);
                    arr[4 * slot + bi].fetch_add(1, Ordering::Relaxed);
                }
            }
            k += 1;
        }
    }
    true
}

fn process_batch_nruns(
    batch: &[ReadPair],
    index: &RegionLocIndex,
    regions: &[TargetRegion],
    nruns: &[Vec<NRun>],
    counts: &[Box<[AtomicU32]>],
    p: &GapFillParams,
) -> (u64, u64) {
    let chunk = (batch.len() / rayon::current_num_threads().max(1)).max(256);
    batch
        .par_chunks(chunk)
        .map(|chunk| {
            let mut hits: Vec<(u32, bool, i64)> = Vec::with_capacity(64);
            let mut reads = 0u64;
            let mut anchored = 0u64;
            for (s1, s2) in chunk {
                for seq in [s1.as_slice(), s2.as_slice()] {
                    if seq.is_empty() {
                        continue;
                    }
                    reads += 1;
                    if count_read_nruns(index, regions, nruns, counts, seq, p, &mut hits) {
                        anchored += 1;
                    }
                }
            }
            (reads, anchored)
        })
        .reduce(|| (0, 0), |a, b| (a.0 + b.0, a.1 + b.1))
}

/// 无列计数需求时的快速路径（--fill-gaps 常态；--ploidy-read-ref 仍走完整
/// 列计数旧路径）。输出与旧路径逐字节一致。
fn fill_region_gaps_without_cols(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    feed: &mut impl FnMut(&mut dyn FnMut(&[ReadPair])) -> Result<(), CommonError>,
    p: &GapFillParams,
    stats: &mut GapFillStats,
) -> Result<(), CommonError> {
    let k = p.k.max(1);
    // 自锚定：填出的样本碱基本身可成为下一轮锚点，迭代向缺口内部延伸
    // （只填 N，仍不读参考等位）。参考锚定保持单轮逐字节旧行为。
    const SELF_MAX_ROUNDS: usize = 4;
    let max_rounds = if p.anchor_source == AnchorSource::Target {
        SELF_MAX_ROUNDS
    } else {
        1
    };
    let mut touched_any = vec![false; regions.len()];
    for round in 0..max_rounds {
        if !regions.iter().any(|r| r.seq.contains(&b'N')) {
            break;
        }
        let index = RegionLocIndex::build(refs, regions, k, p.anchor_source, p.ref_fallback);
        let nruns: Vec<Vec<NRun>> = regions.par_iter().map(|r| n_runs_for_seq(&r.seq)).collect();
        let counts: Vec<Box<[AtomicU32]>> = nruns
            .par_iter()
            .map(|runs| {
                let total: usize = runs.iter().map(|r| r.len).sum();
                if total == 0 {
                    Vec::new().into_boxed_slice()
                } else {
                    (0..4 * total)
                        .map(|_| AtomicU32::new(0))
                        .collect::<Vec<_>>()
                        .into_boxed_slice()
                }
            })
            .collect();
        let mut round_reads = 0u64;
        let mut round_anchored = 0u64;
        feed(&mut |batch| {
            if batch.is_empty() {
                return;
            }
            let (reads, anchored) = process_batch_nruns(batch, &index, regions, &nruns, &counts, p);
            round_reads += reads;
            round_anchored += anchored;
        })?;
        let decisions: Vec<Vec<(usize, u8)>> = nruns
            .par_iter()
            .zip(counts.par_iter())
            .enumerate()
            .map(|(ri, (runs, arr))| {
                let mut out: Vec<(usize, u8)> = Vec::new();
                if runs.is_empty() || arr.is_empty() {
                    return out;
                }
                let r = &regions[ri];
                let refseq = &refs[r.def.seqid_idx].seq;
                let rstart = r.def.start.max(0) as usize;
                for run in runs {
                    for k in 0..run.len {
                        let off = run.start + k;
                        let slot = run.slot + k;
                        let c = [
                            arr[4 * slot].load(Ordering::Relaxed),
                            arr[4 * slot + 1].load(Ordering::Relaxed),
                            arr[4 * slot + 2].load(Ordering::Relaxed),
                            arr[4 * slot + 3].load(Ordering::Relaxed),
                        ];
                        let total: u32 = c.iter().sum();
                        if total < p.min_depth {
                            continue;
                        }
                        let max = *c.iter().max().unwrap();
                        if (max as f64) < p.min_frac * total as f64 {
                            continue;
                        }
                        let mut chosen = 0usize;
                        let mut best = 0u32;
                        for (i, &v) in c.iter().enumerate() {
                            if v > best {
                                best = v;
                                chosen = i;
                            }
                        }
                        if p.anchor_source == AnchorSource::Reference {
                            if let Some(rb) = refseq.get(rstart + off).copied().and_then(base_idx) {
                                if c[rb] == max {
                                    chosen = rb;
                                }
                            }
                        }
                        out.push((off, base_of(chosen)));
                    }
                }
                out
            })
            .collect();
        let mut round_filled = 0u64;
        for (ri, fills) in decisions.into_iter().enumerate() {
            if fills.is_empty() {
                continue;
            }
            round_filled += fills.len() as u64;
            if !touched_any[ri] {
                touched_any[ri] = true;
                stats.regions_touched += 1;
            }
            let r = &mut regions[ri];
            for (off, b) in fills {
                r.seq[off] = b;
            }
            r.covered = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
        }
        stats.filled_positions += round_filled;
        stats.reads = round_reads;
        stats.anchored_reads = round_anchored;
        if round_filled == 0 {
            break;
        }
        let _ = round;
    }
    Ok(())
}

fn fill_region_gaps_with(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    mut feed: impl FnMut(&mut dyn FnMut(&[ReadPair])) -> Result<(), CommonError>,
    p: &GapFillParams,
    collect_cols: bool,
) -> Result<(GapFillStats, Option<ReadColumnCounts>), CommonError> {
    let mut stats = GapFillStats::default();
    if regions.is_empty() {
        return Ok((stats, None));
    }
    if !collect_cols {
        fill_region_gaps_without_cols(regions, refs, &mut feed, p, &mut stats)?;
        return Ok((stats, None));
    }
    let k = p.k.max(1);
    let index = RegionLocIndex::build(refs, regions, k, p.anchor_source, p.ref_fallback);

    // 只为含 N 的 region 分配计数数组（每个位置 4 × u32）。
    let counts: Vec<Box<[AtomicU32]>> = regions
        .par_iter()
        .map(|r| {
            if r.seq.contains(&b'N') {
                (0..4 * r.seq.len())
                    .map(|_| AtomicU32::new(0))
                    .collect::<Vec<_>>()
                    .into_boxed_slice()
            } else {
                Vec::new().into_boxed_slice()
            }
        })
        .collect();
    let col_counts: Option<Vec<Box<[AtomicU32]>>> = if collect_cols {
        Some(
            regions
                .par_iter()
                .map(|r| {
                    (0..4 * r.seq.len())
                        .map(|_| AtomicU32::new(0))
                        .collect::<Vec<_>>()
                        .into_boxed_slice()
                })
                .collect(),
        )
    } else {
        None
    };

    feed(&mut |batch| {
        if batch.is_empty() {
            return;
        }
        let (reads, anchored) =
            process_batch(batch, &index, regions, &counts, col_counts.as_deref(), p);
        stats.reads += reads;
        stats.anchored_reads += anchored;
    })?;

    // 逐 region 决策。先收集，再统一写入，避免不可变/可变借用冲突。
    let decisions: Vec<Vec<(usize, u8)>> = counts
        .par_iter()
        .enumerate()
        .map(|(ri, arr)| {
            let mut out: Vec<(usize, u8)> = Vec::new();
            if arr.is_empty() {
                return out;
            }
            let r = &regions[ri];
            let refseq = &refs[r.def.seqid_idx].seq;
            let rstart = r.def.start.max(0) as usize;
            for off in 0..r.seq.len() {
                if r.seq[off] != b'N' {
                    continue;
                }
                let c = [
                    arr[4 * off].load(Ordering::Relaxed),
                    arr[4 * off + 1].load(Ordering::Relaxed),
                    arr[4 * off + 2].load(Ordering::Relaxed),
                    arr[4 * off + 3].load(Ordering::Relaxed),
                ];
                let total: u32 = c.iter().sum();
                if total < p.min_depth {
                    continue;
                }
                let max = *c.iter().max().unwrap();
                if (max as f64) < p.min_frac * total as f64 {
                    continue;
                }
                let mut chosen = 0usize;
                let mut best = 0u32;
                for (i, &v) in c.iter().enumerate() {
                    if v > best {
                        best = v;
                        chosen = i;
                    }
                }
                // 与参考碱基平票时选参考，减少杂合位点的无谓漂移。
                if let Some(rb) = refseq.get(rstart + off).copied().and_then(base_idx) {
                    if c[rb] == max {
                        chosen = rb;
                    }
                }
                out.push((off, base_of(chosen)));
            }
            out
        })
        .collect();

    for (ri, fills) in decisions.into_iter().enumerate() {
        if fills.is_empty() {
            continue;
        }
        stats.regions_touched += 1;
        stats.filled_positions += fills.len() as u64;
        let r = &mut regions[ri];
        for (off, b) in fills {
            r.seq[off] = b;
        }
        r.covered = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
    }
    let out_cols = col_counts.map(|v| ReadColumnCounts {
        cols: v
            .into_par_iter()
            .map(|arr| {
                arr.iter()
                    .map(col_count_u8)
                    .collect::<Vec<u8>>()
                    .into_boxed_slice()
            })
            .collect(),
    });
    Ok((stats, out_cols))
}

/// 给 `--phase` 用的 gapfill 候选缓存：一次 reads 扫描同时算出每个 region
/// 每个位置的"如果该位是 N 会填什么碱基"（0=不填；否则 A/C/G/T），
/// 以及每个 region 的锚定 read 端数。phase 分相重抽取直接按当前 N 掩码
/// 套用，无需再扫 reads；统计（reads / anchored / filled / regions）按原始
/// had-N 语义精确重建。
#[derive(Debug, Default, Clone)]
pub struct GapFillCache {
    pub cand: Vec<Vec<u8>>,
    pub anchored_by_region: Vec<u64>,
    pub reads: u64,
}

impl GapFillCache {
    /// 把候选缓存按当前 region.seq 的 N 位置套用（只填 N），返回与重跑
    /// `gapfill` 逐项一致的统计（reads/anchored/filled/regions）。
    pub fn apply(&self, regions: &mut [TargetRegion]) -> GapFillStats {
        let mut st = GapFillStats {
            reads: self.reads,
            ..Default::default()
        };
        for (ri, r) in regions.iter_mut().enumerate() {
            let had_n = r.seq.contains(&b'N');
            if had_n {
                st.anchored_reads += self.anchored_by_region.get(ri).copied().unwrap_or(0);
            }
            let Some(cand) = self.cand.get(ri) else {
                continue;
            };
            if cand.len() != r.seq.len() {
                continue;
            }
            let mut nfill = 0u64;
            for (off, &bc) in cand.iter().enumerate() {
                if r.seq[off] == b'N' && bc != 0 {
                    r.seq[off] = bc;
                    nfill += 1;
                }
            }
            if nfill > 0 {
                st.regions_touched += 1;
                st.filled_positions += nfill;
                r.covered = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
            }
        }
        st
    }
}

/// 收集候选缓存的全位置计数版 read 累加（与 `count_read` 同样的锚定判据，
/// 但不过滤 N 位置；每个成功锚定的 read 端计入其所落 region 的 anchored 计数）。
#[allow(clippy::too_many_arguments)]
fn count_read_all(
    index: &RegionLocIndex,
    regions: &[TargetRegion],
    counts: &[Box<[AtomicU32]>],
    anchored: &[AtomicU64],
    seq: &[u8],
    p: &GapFillParams,
    hits: &mut Vec<(u32, bool, i64)>,
) -> bool {
    let Some((rid, start, plus)) = index.anchor(seq, p, hits) else {
        return false;
    };
    let Some(arr) = counts.get(rid) else {
        return false;
    };
    if arr.is_empty() {
        return false;
    }
    anchored[rid].fetch_add(1, Ordering::Relaxed);
    let r = &regions[rid];
    let rlen = r.seq.len() as i64;
    let l = seq.len() as i64;
    for (i, &b) in seq.iter().enumerate() {
        let b = if plus { b } else { comp(b) };
        let Some(bi) = base_idx(b) else {
            continue;
        };
        let off = if plus {
            start + i as i64
        } else {
            start + (l - 1 - i as i64)
        };
        if off < 0 || off >= rlen {
            continue;
        }
        arr[4 * off as usize + bi].fetch_add(1, Ordering::Relaxed);
    }
    true
}

fn process_batch_all(
    batch: &[ReadPair],
    index: &RegionLocIndex,
    regions: &[TargetRegion],
    counts: &[Box<[AtomicU32]>],
    anchored: &[AtomicU64],
    p: &GapFillParams,
) -> u64 {
    let chunk = (batch.len() / rayon::current_num_threads().max(1)).max(256);
    batch
        .par_chunks(chunk)
        .map(|chunk| {
            let mut hits: Vec<(u32, bool, i64)> = Vec::with_capacity(64);
            let mut reads = 0u64;
            for (s1, s2) in chunk {
                for seq in [s1.as_slice(), s2.as_slice()] {
                    if seq.is_empty() {
                        continue;
                    }
                    reads += 1;
                    let _ = count_read_all(index, regions, counts, anchored, seq, p, &mut hits);
                }
            }
            reads
        })
        .reduce(|| 0, |a, b| a + b)
}

fn fill_region_gaps_collect_with(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    mut feed: impl FnMut(&mut dyn FnMut(&[ReadPair])) -> Result<(), CommonError>,
    p: &GapFillParams,
) -> Result<(GapFillStats, GapFillCache), CommonError> {
    let k = p.k.max(1);
    let index = RegionLocIndex::build(refs, regions, k, p.anchor_source, p.ref_fallback);
    let counts: Vec<Box<[AtomicU32]>> = regions
        .par_iter()
        .map(|r| {
            (0..4 * r.seq.len())
                .map(|_| AtomicU32::new(0))
                .collect::<Vec<_>>()
                .into_boxed_slice()
        })
        .collect();
    let anchored: Vec<AtomicU64> = (0..regions.len()).map(|_| AtomicU64::new(0)).collect();
    let mut reads = 0u64;
    feed(&mut |batch| {
        if batch.is_empty() {
            return;
        }
        reads += process_batch_all(batch, &index, regions, &counts, &anchored, p);
    })?;
    let anchored_by_region: Vec<u64> = anchored.iter().map(|a| a.load(Ordering::Relaxed)).collect();
    let cand: Vec<Vec<u8>> = regions
        .par_iter()
        .zip(counts.par_iter())
        .map(|(r, arr)| {
            let mut out = vec![0u8; r.seq.len()];
            if arr.is_empty() {
                return out;
            }
            let refseq = &refs[r.def.seqid_idx].seq;
            let rstart = r.def.start.max(0) as usize;
            for (off, slot) in out.iter_mut().enumerate() {
                let c = [
                    arr[4 * off].load(Ordering::Relaxed),
                    arr[4 * off + 1].load(Ordering::Relaxed),
                    arr[4 * off + 2].load(Ordering::Relaxed),
                    arr[4 * off + 3].load(Ordering::Relaxed),
                ];
                let total: u32 = c.iter().sum();
                if total < p.min_depth {
                    continue;
                }
                let max = *c.iter().max().unwrap();
                if (max as f64) < p.min_frac * total as f64 {
                    continue;
                }
                let mut chosen = 0usize;
                let mut best = 0u32;
                for (i, &v) in c.iter().enumerate() {
                    if v > best {
                        best = v;
                        chosen = i;
                    }
                }
                if let Some(rb) = refseq.get(rstart + off).copied().and_then(base_idx) {
                    if c[rb] == max {
                        chosen = rb;
                    }
                }
                *slot = base_of(chosen);
            }
            out
        })
        .collect();
    let cache = GapFillCache {
        cand,
        anchored_by_region,
        reads,
    };
    let mut st = cache.apply(regions);
    // apply 不涉及 reads/anchored 的 source 区分；reads 已填入 st；这里无须复制。
    let _ = &mut st;
    // apply 已按 had-N 汇总 anchored 与 filled；与原始容器语义一致。
    Ok((st, cache))
}

/// 复用计数阶段缓存 reads，收集 gapfill 候选缓存（供 `--phase` 分相复用）。
pub fn fill_region_gaps_cached_collect(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    p: &GapFillParams,
) -> Result<(GapFillStats, GapFillCache), CommonError> {
    if regions.is_empty() || cache.is_empty() {
        return Ok((GapFillStats::default(), GapFillCache::default()));
    }
    fill_region_gaps_collect_with(
        regions,
        refs,
        |cb| {
            cache.for_each_batch(BATCH_PAIRS, |b| cb(b));
            Ok(())
        },
        p,
    )
}

/// 文件流建 reads 路径的 gapfill 候选缓存收集。
pub fn fill_region_gaps_collect(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    p: &GapFillParams,
) -> Result<(GapFillStats, GapFillCache), CommonError> {
    if regions.is_empty() || left.is_empty() {
        return Ok((GapFillStats::default(), GapFillCache::default()));
    }
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BATCH_PAIRS);
    fill_region_gaps_collect_with(
        regions,
        refs,
        |cb| {
            for_each_read(left, right, seq_type, |a, b| {
                batch.push((a.to_vec(), b.to_vec()));
                if batch.len() >= BATCH_PAIRS {
                    cb(&batch);
                    batch.clear();
                }
            })?;
            if !batch.is_empty() {
                cb(&batch);
            }
            Ok(())
        },
        p,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::target::{RegionDef, TargetRegion};
    use std::fs;
    use std::path::Path;

    fn rand_seq(n: usize, mut seed: u64) -> Vec<u8> {
        let mut out = Vec::with_capacity(n);
        for _ in 0..n {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            out.push(b"ACGT"[((seed >> 33) & 3) as usize]);
        }
        out
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect()
    }

    fn write_fastq(path: &Path, reads: &[Vec<u8>]) {
        let mut s = String::new();
        for (i, r) in reads.iter().enumerate() {
            s.push_str(&format!("@r{i}\n"));
            s.push_str(std::str::from_utf8(r).unwrap());
            s.push_str("\n+\n");
            s.push_str(&"I".repeat(r.len()));
            s.push('\n');
        }
        fs::write(path, s).unwrap();
    }

    fn region(refseq: &[u8], seq: Vec<u8>) -> TargetRegion {
        TargetRegion {
            def: RegionDef {
                seqid_idx: 0,
                start: 0,
                end: refseq.len() as i64,
                genes: Vec::new(),
            },
            covered: seq.iter().filter(|&&b| b != b'N').count() as u64,
            seq,
            depth_sum: 0,
            placements: Vec::new(),
        }
    }

    #[test]
    fn column_counter_saturates_without_wrapping() {
        let a = AtomicU32::new(65_536);
        assert_eq!(col_count_u8(&a), 255);
        let b = AtomicU32::new(255);
        assert_eq!(col_count_u8(&b), 255);
        let c = AtomicU32::new(300);
        assert_eq!(col_count_u8(&c), 255);
    }

    #[test]
    fn fills_short_gap_from_reads_and_keeps_existing_bases() {
        let refseq = rand_seq(600, 7);
        let mut rseq = refseq.clone();
        for b in &mut rseq[250..256] {
            *b = b'N';
        }
        // 250..256 原为 6 bp；另把一个非连续位置也置 N，验证单碱基缺口同样可填。
        rseq[100] = b'N';

        let mut reads: Vec<Vec<u8>> = Vec::new();
        for start in (0..=refseq.len() - 150).step_by(10) {
            reads.push(refseq[start..start + 150].to_vec());
            reads.push(revcomp(&refseq[start..start + 150]));
        }

        // 测试文件放在工作区 target/ 下，不写 /tmp。
        let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("reseq-gapfill-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);

        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut regions = vec![region(&refseq, rseq)];
        let p = GapFillParams::default();
        let st = fill_region_gaps(&mut regions, &refs, &[fq], &[], SeqType::Fq, &p).unwrap();

        assert_eq!(regions[0].seq[250..256], refseq[250..256]);
        assert_eq!(regions[0].seq[100], refseq[100]);
        assert!(st.filled_positions >= 7, "stats={st:?}");
        assert_eq!(st.regions_touched, 1);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn self_anchor_fills_when_reference_diverged() {
        let refseq = rand_seq(600, 7);
        // 目标样本与参考高度分歧（每 7 bp 改一个碱基），参考 k-mer 无法锚定
        // 样本 reads；自锚定只看目标样本序列，仍能填洞。
        let mut target = refseq.clone();
        for (i, b) in target.iter_mut().enumerate() {
            if i % 7 == 3 {
                *b = if *b == b'A' { b'C' } else { b'A' };
            }
        }
        let sample = target.clone();
        let mut rseq = target;
        for b in &mut rseq[250..256] {
            *b = b'N';
        }
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for start in (0..=sample.len() - 150).step_by(10) {
            reads.push(sample[start..start + 150].to_vec());
            reads.push(revcomp(&sample[start..start + 150]));
        }
        let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("reseq-gapfill-self-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);

        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq,
        }];
        let mut regions = vec![region(&refs[0].seq, rseq)];
        let mut p = GapFillParams::default();
        p.anchor_source = AnchorSource::Reference;
        let st_ref =
            fill_region_gaps(&mut regions, &refs, &[fq.clone()], &[], SeqType::Fq, &p).unwrap();
        assert_eq!(
            st_ref.filled_positions, 0,
            "ref anchor should fail on diverged sample"
        );

        let mut regions_t = vec![region(&refs[0].seq, {
            let mut v = sample.clone();
            for b in &mut v[250..256] {
                *b = b'N';
            }
            v
        })];
        p.anchor_source = AnchorSource::Target;
        let st_self = fill_region_gaps(&mut regions_t, &refs, &[fq], &[], SeqType::Fq, &p).unwrap();
        assert_eq!(regions_t[0].seq[250..256], sample[250..256]);
        assert!(st_self.filled_positions >= 6, "stats={st_self:?}");
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn fills_from_reverse_reads_only() {
        let refseq = rand_seq(500, 23);
        let mut rseq = refseq.clone();
        for b in &mut rseq[220..228] {
            *b = b'N';
        }
        let reads: Vec<Vec<u8>> = (0..=refseq.len() - 150)
            .step_by(8)
            .map(|start| revcomp(&refseq[start..start + 150]))
            .collect();

        let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("reseq-gapfill-rev-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);

        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut regions = vec![region(&refseq, rseq)];
        let st = fill_region_gaps(
            &mut regions,
            &refs,
            &[fq],
            &[],
            SeqType::Fq,
            &GapFillParams::default(),
        )
        .unwrap();

        assert_eq!(regions[0].seq[220..228], refseq[220..228]);
        assert!(st.filled_positions >= 8, "stats={st:?}");
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn does_not_fill_below_min_depth() {
        let refseq = rand_seq(400, 11);
        let mut rseq = refseq.clone();
        for b in &mut rseq[180..186] {
            *b = b'N';
        }
        // 仅一条 read 跨过缺口：深度 1 < min_depth(3)，必须保持 N。
        let reads = vec![refseq[150..300].to_vec()];

        let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!(
                "reseq-gapfill-lowdepth-test-{}",
                std::process::id()
            ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);

        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut regions = vec![region(&refseq, rseq)];
        let st = fill_region_gaps(
            &mut regions,
            &refs,
            &[fq],
            &[],
            SeqType::Fq,
            &GapFillParams::default(),
        )
        .unwrap();

        assert!(regions[0].seq[180..186].iter().all(|&b| b == b'N'));
        assert_eq!(st.filled_positions, 0, "stats={st:?}");
        let _ = fs::remove_dir_all(&dir);
    }
}

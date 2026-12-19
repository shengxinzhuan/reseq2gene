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
use std::sync::atomic::{AtomicU32, Ordering};

use rayon::prelude::*;

use reseq_common::error::CommonError;
use reseq_kmer::counter::{for_each_read, ReadCache, ReadPair};
use reseq_kmer::{kmer, SeqType};

use crate::target::{pack_loc, unpack_loc, RefRecord, TargetRegion};
use crate::ukindex::UniqueIndex;

const BATCH_PAIRS: usize = 8192;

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
    /// 主碱基最低占比；50/50 杂合位点也会被填（平票优先参考碱基）。
    pub min_frac: f64,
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
}

impl RegionLocIndex {
    fn build(refs: &[RefRecord], regions: &[TargetRegion], k: usize) -> Self {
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
        let locs = UniqueIndex::build(&seqs, k, |ri, pos, rev| {
            pack_loc(ri as u32, pos as u32, rev)
        });
        Self { k, locs }
    }

    /// read → (region, 起点, 是否与参考同向)。要求一个明显占优的簇。
    fn anchor(
        &self,
        seq: &[u8],
        p: &GapFillParams,
        hits: &mut Vec<(u32, bool, i64)>,
    ) -> Option<(usize, i64, bool)> {
        let l = seq.len();
        if l < self.k {
            return None;
        }
        hits.clear();
        kmer::for_each_kmer_pos(seq, self.k, |off, canon, read_rev| {
            if off % p.stride != 0 {
                return;
            }
            let Some(packed) = self.locs.get(canon) else {
                return;
            };
            let (rid, pos, ref_rev) = unpack_loc(packed);
            let plus = read_rev == ref_rev;
            let start = if plus {
                pos as i64 - off as i64
            } else {
                pos as i64 - (l - self.k - off) as i64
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
    let k = p.k.max(1);
    let index = RegionLocIndex::build(refs, regions, k);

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

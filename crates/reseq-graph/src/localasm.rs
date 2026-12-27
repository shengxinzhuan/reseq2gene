//! 区域局部组装（`--local-assemble`）：用招募到每个 target region 的 reads
//! 做小型 de Bruijn 图 → unitig → 贪心链化，再把组装 contig 按唯一 k-mer
//! 分段投影回 region 坐标，填补 P0（读段共识）仍然留下的长缺口。
//!
//! 与全局组装的区别：
//! - 输入只有落在一个 region（及其 PE mate）的 reads，图规模从 7 亿 k-mer
//!   降到单区域几十万，重复/远端分支大幅减少；
//! - k 更大（默认 31），且只保留 coverage ≥ min_cov 的 k-mer，错误分支少；
//! - unitig 之间用 (k-1) 精确重叠贪心连接，遇到 >max_branch 个后继就停止，
//!   杂合 SNP 的两个等价分支按覆盖度/编号确定性地选一条（得到单条 haplotype
//!   路径，足够基因预测）；
//! - contig 投影按 k-mer offset 分段：indel 处 offset 跳变，不要求全局仿射
//!   对齐，避免 1–2 bp indel 导致整条 contig 错位。
//!
//! 读段分箱：第一遍流式读 FASTQ，按锚定 region 写入 work 目录下的 64 个
//! 二进制 bin（不写 /tmp）；第二遍逐 bin 载入、按 region 分组并行组装，内存
//! 有界。默认关闭，不改变旧输出。

use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use reseq_common::error::CommonError;
use reseq_kmer::counter::{for_each_read, CompactCounter, ReadCache, ReadPair};
use reseq_kmer::{kmer, SeqType};

/// 分箱/回读的批量大小（条读段对）
pub(crate) const BIN_BATCH: usize = 8192;

use crate::builder::{build_unitigs_for_bucket, revcomp_seq, SolidView};
use crate::target::{
    pack_loc, unpack_loc, PlacementSource, RefRecord, TargetPlacement, TargetRegion,
};
use crate::types::Unitig;
use crate::ukindex::UniqueIndex;

const NBINS: usize = 64;

type FillList = Vec<(usize, u8)>;
type AssembledExtra = Vec<(Vec<u8>, f64, TargetPlacement)>;
type RegionAsmOut = (
    u32,
    usize,
    u64,
    FillList,
    bool,
    AssembledExtra,
    Vec<(u32, u32)>,
    Option<Vec<u8>>,
);

#[derive(Debug, Clone)]
pub struct LocalAsmParams {
    /// 局部组装的 k（默认 31）。
    pub k: usize,
    /// 建图保留的最低 k-mer 覆盖度（默认 2）。
    pub min_cov: u16,
    /// 一个 region 至少多少条 reads 才尝试组装。
    pub min_reads: usize,
    /// 输出 contig 最短长度（默认 100）。
    pub min_contig_bp: usize,
    /// 链化时最多允许的分支数；超过即停止（默认 2）。
    pub max_branch: usize,
    /// 每个 region 参与组装的 reads 上限（防止超大区域爆内存）。
    pub max_reads: usize,
    /// 投影 contig 时的锚定 k 与采样步长。
    pub anchor_k: usize,
    pub stride: usize,
    /// 填洞门槛。
    pub min_depth: u32,
    pub min_frac: f64,
    /// 额外收集局部组装 contig 作为 ploidy 证据（默认 false = 逐字节旧行为）。
    pub collect_evidence: bool,
    /// 从分箱 reads 收集 placement 间 read 连锁边（opt-in ploidy-read-phase）。
    pub collect_phase: bool,
}

impl Default for LocalAsmParams {
    fn default() -> Self {
        Self {
            k: 31,
            min_cov: 2,
            min_reads: 20,
            min_contig_bp: 100,
            max_branch: 2,
            max_reads: 2_000_000,
            anchor_k: 21,
            stride: 4,
            min_depth: 1,
            min_frac: 0.5,
            collect_evidence: false,
            collect_phase: false,
        }
    }
}

/// 局部组装 contig 证据（按 region 存放；仅 `collect_evidence` 时非空）。
/// `unitigs` 为全部画布内局部 contig 的拼接序列与覆盖度；`placements[r]`
/// 指向 `unitigs` 的 placement（region 局部坐标，source=Dna）。只供 ploidy
/// 旁路消费，不写入任何 target_* 产物。
#[derive(Debug, Clone, Default)]
pub struct LocalAsmEvidence {
    pub unitigs: Vec<crate::types::Unitig>,
    pub placements: Vec<Vec<TargetPlacement>>,
    /// 补洞阶段锚定 reads 的逐列碱基计数（仅 `--ploidy-read-ref` 收集）。
    pub read_cols: Option<crate::gapfill::ReadColumnCounts>,
    /// 每 region 的 placement 索引对：同一 read 完整包含两条 placement 序列
    /// 的共现连锁证据（仅 `--ploidy-read-phase` / collect_phase 收集）。
    pub phase_links: Vec<Vec<(u32, u32)>>,
}

/// `--phase` 分相复用的 local-assembly 候选缓存：一次 reads 扫描把每个
/// region 每个位置的"若为 N 则填什么碱基"以及每 region 的统计元数据缓存，
/// 分相重抽取直接按当前 N 掩码套用（无需重跑分箱/局部组装）。
#[derive(Debug, Default, Clone)]
pub struct LocalAsmCache {
    /// 每 region 每位置候选碱基（0=不填；否则 A/C/G/T）；空 = 无候选。
    pub cand: Vec<Vec<u8>>,
    /// 每 region 分箱 read 数（`reads.len()`，含低于 min_reads 的）。
    pub binned_reads: Vec<u64>,
    /// 每 region assemble_region 返回的 contig 数与 bp。
    pub ncontig: Vec<u32>,
    pub contig_bp: Vec<u64>,
    pub reads_seen: u64,
    pub reads_binned: u64,
    pub pairs_binned: u64,
}

impl LocalAsmCache {
    /// 把候选缓存套用到当前 regions（只填 N），返回与重跑 local-assembly
    /// 逐项一致的统计（attempted/skipped/contigs/filled）。
    pub fn apply(&self, regions: &mut [TargetRegion], p: &LocalAsmParams) -> LocalAsmStats {
        let mut st = LocalAsmStats {
            reads_seen: self.reads_seen,
            reads_binned: self.reads_binned,
            pairs_binned: self.pairs_binned,
            ..Default::default()
        };
        for (ri, r) in regions.iter_mut().enumerate() {
            if !r.seq.contains(&b'N') {
                continue;
            }
            let binned = self.binned_reads.get(ri).copied().unwrap_or(0) as usize;
            if binned >= p.min_reads {
                st.regions_attempted += 1;
                if binned > p.max_reads {
                    st.skipped_big += 1;
                }
                let nc = self.ncontig.get(ri).copied().unwrap_or(0) as usize;
                if nc > 0 {
                    st.regions_with_contigs += 1;
                    st.contigs += nc;
                    st.contig_bp += self.contig_bp.get(ri).copied().unwrap_or(0);
                }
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
                st.regions_filled += 1;
                st.filled_positions += nfill;
                r.covered = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
            }
        }
        st
    }
}

#[derive(Debug, Clone, Default)]
pub struct LocalAsmStats {
    pub reads_seen: u64,
    pub reads_binned: u64,
    pub pairs_binned: u64,
    pub regions_attempted: usize,
    pub regions_with_contigs: usize,
    pub contigs: usize,
    pub contig_bp: u64,
    pub filled_positions: u64,
    pub regions_filled: usize,
    pub skipped_big: usize,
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

/// 全局 region 唯一 k-mer 索引：只用来判断一条 read/read pair 属于哪个 region。
struct RegionAnchorIndex {
    k: usize,
    locs: UniqueIndex,
}

impl RegionAnchorIndex {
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

    /// 只回答"属于哪个 region"：按命中总数选最优 region，要求 ≥2× 次优。
    /// 不要求 offset 同簇，因此含 indel 的 read 也能被招募（供局部组装）。
    fn anchor_region(
        &self,
        seq: &[u8],
        stride: usize,
        rid_hits: &mut Vec<u32>,
        groups: &mut Vec<(u32, usize)>,
    ) -> Option<u32> {
        if seq.len() < self.k {
            return None;
        }
        rid_hits.clear();
        kmer::for_each_kmer_pos(seq, self.k, |off, canon, _rev| {
            if off % stride != 0 {
                return;
            }
            if let Some(packed) = self.locs.get(canon) {
                let (rid, _, _) = unpack_loc(packed);
                rid_hits.push(rid);
            }
        });
        if rid_hits.len() < 2 {
            return None;
        }
        // read 命中的 region 通常只有 1–3 个；用线性小表代替逐 read 排序，
        // 避免 6千万条 read × 排序/分配的开销。
        groups.clear();
        for &rid in rid_hits.iter() {
            if let Some(g) = groups.iter_mut().find(|g| g.0 == rid) {
                g.1 += 1;
            } else {
                groups.push((rid, 1));
            }
        }
        let mut best_rid = 0u32;
        let mut best = 0usize;
        let mut second = 0usize;
        for &(rid, c) in groups.iter() {
            if c > best || (c == best && rid < best_rid) {
                second = second.max(best);
                best = c;
                best_rid = rid;
            } else {
                second = second.max(c);
            }
        }
        if best < 2 || (second > 0 && best < 2 * second) {
            return None;
        }
        Some(best_rid)
    }
}

/// 单 region 的参考唯一 k-mer 表（用于把组装 contig 投影回坐标）。
struct LocalRefIndex {
    k: usize,
    map: FxHashMap<u64, (u32, bool)>,
}

impl LocalRefIndex {
    fn build(refs: &[RefRecord], r: &TargetRegion, k: usize) -> Self {
        let seq = &refs[r.def.seqid_idx].seq;
        let s = r.def.start.max(0) as usize;
        let e = (r.def.end.max(0) as usize).min(seq.len());
        let mut map: FxHashMap<u64, (u32, bool)> =
            FxHashMap::with_capacity_and_hasher(e.saturating_sub(s), Default::default());
        if e.saturating_sub(s) >= k {
            kmer::for_each_kmer_pos(&seq[s..e], k, |pos, canon, rev| {
                match map.entry(canon) {
                    std::collections::hash_map::Entry::Vacant(v) => {
                        v.insert((pos as u32, rev));
                    }
                    std::collections::hash_map::Entry::Occupied(mut o) => {
                        // 重复 k-mer 不是唯一锚点。
                        o.insert((u32::MAX, false));
                    }
                }
            });
        }
        Self { k, map }
    }

    #[inline]
    fn get(&self, canon: u64) -> Option<(u32, bool)> {
        match self.map.get(&canon) {
            Some(&(pos, rev)) if pos != u32::MAX => Some((pos, rev)),
            _ => None,
        }
    }
}

/// 把 unitig 链化成最长路径。分支 > max_branch 时停止；等价分支按覆盖度选择。
fn chain_unitigs(
    unitigs: &[crate::types::Unitig],
    k: usize,
    min_contig_bp: usize,
    max_branch: usize,
) -> Vec<(Vec<u8>, f64)> {
    let n = unitigs.len();
    if n == 0 || k < 2 {
        return Vec::new();
    }
    let kk = k - 1;
    let mut valid = vec![true; n];
    let mut pref = vec![0u64; 2 * n];
    let mut suff = vec![0u64; 2 * n];
    let mut cov = vec![0f64; 2 * n];
    for i in 0..n {
        let s = &unitigs[i].seq;
        if s.len() < k {
            valid[i] = false;
            continue;
        }
        let pf = match kmer::encode(&s[..kk]) {
            Some(v) => v,
            None => {
                valid[i] = false;
                continue;
            }
        };
        let sf = match kmer::encode(&s[s.len() - kk..]) {
            Some(v) => v,
            None => {
                valid[i] = false;
                continue;
            }
        };
        pref[2 * i] = pf;
        suff[2 * i] = sf;
        // 反向朝向：prefix(rc) = rc(suffix), suffix(rc) = rc(prefix)。
        pref[2 * i + 1] = kmer::revcomp(sf, kk);
        suff[2 * i + 1] = kmer::revcomp(pf, kk);
        cov[2 * i] = unitigs[i].cov_mean;
        cov[2 * i + 1] = unitigs[i].cov_mean;
    }

    let mut succ: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
    let mut pred: FxHashMap<u64, usize> = FxHashMap::default();
    for oid in 0..2 * n {
        if !valid[oid / 2] {
            continue;
        }
        succ.entry(pref[oid]).or_default().push(oid);
        *pred.entry(suff[oid]).or_insert(0) += 1;
    }
    // 一个朝向上游数量 = 以该朝向 prefix 为 suffix 的其它 unitig 数。
    let pred_count = |oid: usize| -> usize { pred.get(&pref[oid]).copied().unwrap_or(0) };

    let oriented_seq = |oid: usize| -> Vec<u8> {
        let s = &unitigs[oid / 2].seq;
        if oid % 2 == 0 {
            s.clone()
        } else {
            revcomp_seq(s)
        }
    };

    let mut used = vec![false; n];
    let mut out: Vec<(Vec<u8>, f64)> = Vec::new();

    let mut starts: Vec<usize> = (0..2 * n)
        .filter(|&oid| valid[oid / 2] && !used[oid / 2] && pred_count(oid) == 0)
        .collect();
    starts.sort_unstable();

    let walk = |start: usize, used: &mut [bool], out: &mut Vec<(Vec<u8>, f64)>| {
        if used[start / 2] {
            return;
        }
        let mut seq = oriented_seq(start);
        let mut cov_w = seq.len() as f64;
        let mut cov_sum = cov[start] * cov_w;
        used[start / 2] = true;
        let mut cur = start;
        let mut steps = 0usize;
        while steps < n + 1 {
            steps += 1;
            let Some(cands) = succ.get(&suff[cur]) else {
                break;
            };
            let mut choices: Vec<usize> = cands
                .iter()
                .copied()
                .filter(|&c| !used[c / 2] && c / 2 != cur / 2)
                .collect();
            if choices.is_empty() || choices.len() > max_branch {
                break;
            }
            choices.sort_unstable_by(|&a, &b| {
                cov[b]
                    .partial_cmp(&cov[a])
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.cmp(&b))
            });
            let nxt = choices[0];
            let s = oriented_seq(nxt);
            let added = s.len().saturating_sub(k - 1);
            seq.extend_from_slice(&s[k - 1..]);
            cov_w += added as f64;
            cov_sum += cov[nxt] * added as f64;
            used[nxt / 2] = true;
            cur = nxt;
        }
        if seq.len() >= min_contig_bp {
            let mean = if cov_w > 0.0 { cov_sum / cov_w } else { 0.0 };
            out.push((seq, mean));
        }
    };

    for st in starts {
        walk(st, &mut used, &mut out);
    }
    // 没有起点的环：从任一未用节点走一圈。
    for i in 0..n {
        if valid[i] && !used[i] {
            walk(2 * i, &mut used, &mut out);
        }
    }
    out
}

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

/// 把一个 contig 按唯一 k-mer offset 分段投影到 region 的 N 位置计数。
fn project_contig(
    contig: &[u8],
    r: &TargetRegion,
    idx: &LocalRefIndex,
    runs: &[NRun],
    counts: &mut [[u32; 4]],
    p: &LocalAsmParams,
) -> (u64, Option<(i64, bool, usize)>) {
    let l = contig.len() as i64;
    if l < idx.k as i64 {
        return (0, None);
    }
    let rlen = r.seq.len() as i64;
    let k = idx.k;
    let mut hits = 0u64;
    let mut votes: FxHashMap<(bool, i64), usize> = FxHashMap::default();
    let mut best: Option<((bool, i64), usize)> = None;
    kmer::for_each_kmer_pos(contig, k, |off, canon, read_rev| {
        if off % p.stride != 0 {
            return;
        }
        let Some((pos, ref_rev)) = idx.get(canon) else {
            return;
        };
        hits += 1;
        let plus = read_rev == ref_rev;
        let offset = if plus {
            pos as i64 - off as i64
        } else {
            pos as i64 - (l - k as i64 - off as i64)
        };
        if p.collect_evidence {
            let key = (plus, offset);
            let c = votes.entry(key).or_insert(0);
            *c += 1;
            let c = *c;
            match best {
                Some((bk, bv)) if bv > c || (bv == c && bk < key) => {}
                _ => best = Some((key, c)),
            }
        }
        // 只更新 N 位置的紧凑计数（counts 槽 = NRun.slot + (rp - run.start)）。
        let (r_lo, r_hi) = if plus {
            let lo = offset + off as i64;
            (lo, lo + k as i64)
        } else {
            let lo = offset + l - off as i64 - k as i64;
            (lo, lo + k as i64)
        };
        let lo = r_lo.max(0);
        let hi = r_hi.min(rlen);
        if lo < hi {
            let mut ri = runs.partition_point(|run| (run.start + run.len) as i64 <= lo);
            while ri < runs.len() {
                let run = &runs[ri];
                let a = run.start as i64;
                if a >= hi {
                    break;
                }
                let b_end = (run.start + run.len) as i64;
                let ia = a.max(lo);
                let ib = b_end.min(hi);
                if ia < ib {
                    for rp in ia..ib {
                        let j = if plus {
                            rp - offset
                        } else {
                            offset + l - 1 - rp
                        };
                        if j < 0 || j as usize >= contig.len() {
                            continue;
                        }
                        let base = contig[j as usize];
                        let b = if plus { base } else { comp(base) };
                        if let Some(bi) = base_idx(b) {
                            let slot = run.slot + (rp as usize - run.start);
                            counts[slot][bi] += 1;
                        }
                    }
                }
                ri += 1;
            }
        }
    });
    let placement = best.and_then(|((plus, offset), v)| (v >= 2).then_some((offset, !plus, v)));
    (hits, placement)
}

/// 从 region 分箱 reads 收集 placement 间 read 连锁边。
/// 对长 placement（≥60bp，长基因严格证据口径）在 placement 序列上按固定步长
/// 建 canonical k-mer 种子；一条 read 与 placement 有 ≥40bp 连续精确匹配即
/// 视为支持该 placement（允许 read 只覆盖 contig 的端部，支持跨块连锁）。
/// 同一 read 支持的不同坐标簇按参考坐标连相邻边；输出 placement 索引对
/// （region.placements 下标），排序去重、线程无关确定性。仅作 ploidy 分簇的
/// 附加连锁候选；冲突组件由 ploidy 侧冲突图拦截，绝不在此直接并合。
fn collect_read_phase_links(
    r: &TargetRegion,
    primary: &[Unitig],
    reads: &[Vec<u8>],
) -> Vec<(u32, u32)> {
    const PK: usize = 21;
    const SEED_STEP: usize = 16;
    const MIN_PARTIAL: usize = 40;
    const MIN_PLACEMENT: usize = 60;
    const MAX_SEED_HITS: usize = 64;
    if primary.is_empty() || reads.is_empty() || r.placements.len() < 2 {
        return Vec::new();
    }
    let mut seqs: Vec<Option<Vec<u8>>> = Vec::with_capacity(r.placements.len());
    let mut seeds: FxHashMap<u64, Vec<(u32, u32, bool)>> = FxHashMap::default();
    for (pi, pl) in r.placements.iter().enumerate() {
        let mut seq_opt: Option<Vec<u8>> = None;
        if matches!(pl.source, PlacementSource::Dna) && pl.len >= MIN_PLACEMENT {
            if let Some(u) = primary.get(pl.contig) {
                let qs = pl.qstart;
                let qe = qs.saturating_add(pl.len).min(u.seq.len());
                if qe > qs && qe - qs >= MIN_PLACEMENT {
                    let seg = if pl.flip {
                        let rc = revcomp_seq(&u.seq);
                        rc[qs..qe].to_vec()
                    } else {
                        u.seq[qs..qe].to_vec()
                    };
                    let mut pos = 0usize;
                    while pos + PK <= seg.len() {
                        if let Some(code) = kmer::encode(&seg[pos..pos + PK]) {
                            let canon = kmer::canonical(code, PK);
                            let seed_rev = kmer::revcomp(code, PK) < code;
                            seeds
                                .entry(canon)
                                .or_default()
                                .push((pi as u32, pos as u32, seed_rev));
                        }
                        pos += SEED_STEP;
                    }
                    seq_opt = Some(seg);
                }
            }
        }
        seqs.push(seq_opt);
    }
    if seeds.is_empty() {
        return Vec::new();
    }
    let mut links: Vec<(u32, u32)> = Vec::new();
    let mut matched: Vec<u32> = Vec::new();
    for read in reads {
        if read.len() < PK {
            continue;
        }
        matched.clear();
        let mut hit_count = 0usize;
        kmer::for_each_kmer_pos(read, PK, |off, canon, read_rev| {
            if hit_count > 512 {
                return;
            }
            let Some(list) = seeds.get(&canon) else {
                return;
            };
            if list.len() > MAX_SEED_HITS {
                return;
            }
            for &(pi, pos, seed_rev) in list {
                hit_count += 1;
                if matched.contains(&pi) {
                    continue;
                }
                let Some(seg) = seqs[pi as usize].as_deref() else {
                    continue;
                };
                let pos = pos as usize;
                let plus = read_rev == seed_rev;
                let mut mlen = PK;
                if plus {
                    let mut l = 0usize;
                    while off > l && pos > l && read[off - 1 - l] == seg[pos - 1 - l] {
                        l += 1;
                    }
                    let mut rr = 0usize;
                    while off + PK + rr < read.len()
                        && pos + PK + rr < seg.len()
                        && read[off + PK + rr] == seg[pos + PK + rr]
                    {
                        rr += 1;
                    }
                    mlen += l + rr;
                } else {
                    let mut l = 0usize;
                    while off > l
                        && pos + PK + l < seg.len()
                        && read[off - 1 - l] == comp(seg[pos + PK + l])
                    {
                        l += 1;
                    }
                    let mut rr = 0usize;
                    while off + PK + rr < read.len()
                        && rr < pos
                        && read[off + PK + rr] == comp(seg[pos - 1 - rr])
                    {
                        rr += 1;
                    }
                    mlen += l + rr;
                }
                if mlen >= MIN_PARTIAL {
                    matched.push(pi);
                }
            }
        });
        if matched.len() < 2 {
            continue;
        }
        matched.sort_unstable_by_key(|&pi| {
            let pl = &r.placements[pi as usize];
            (pl.start, pl.start + pl.len as i64, pi)
        });
        // 仅把与当前簇重叠 >=60bp（ploidy 可比阈值）的匹配归为一簇；重叠不足
        // 60bp 的相邻碎片在 ploidy 中无法比对、正是需要 read 连锁桥接的组件。
        let mut reps: Vec<u32> = Vec::new();
        let mut cur_end = i64::MIN;
        for &pi in &matched {
            let pl = &r.placements[pi as usize];
            let st = pl.start;
            let en = pl.start + pl.len as i64;
            if reps.is_empty() || st > cur_end - MIN_PLACEMENT as i64 {
                reps.push(pi);
                cur_end = en;
            } else if en > cur_end {
                cur_end = en;
            }
        }
        for w in reps.windows(2) {
            let (a, b) = (w[0], w[1]);
            if a != b {
                links.push(if a < b { (a, b) } else { (b, a) });
            }
        }
    }
    links.sort_unstable();
    links.dedup();
    links
}

fn assemble_region(
    r: &TargetRegion,
    refs: &[RefRecord],
    reads: &[Vec<u8>],
    p: &LocalAsmParams,
    collect_candidates: bool,
) -> (usize, u64, FillList, AssembledExtra, Option<Vec<u8>>) {
    let mut counter = CompactCounter::new();
    for s in reads {
        kmer::for_each_kmer(s, p.k, |x| counter.add(x));
    }
    let view = SolidView {
        inner: &counter,
        min_cov: p.min_cov,
    };
    let unitigs = build_unitigs_for_bucket(&view, p.k);
    let contigs = chain_unitigs(&unitigs, p.k, p.min_contig_bp, p.max_branch);
    if contigs.is_empty() {
        return (0, 0, Vec::new(), Vec::new(), None);
    }
    let idx = LocalRefIndex::build(refs, r, p.anchor_k);
    let runs = if collect_candidates {
        if r.seq.is_empty() {
            Vec::new()
        } else {
            vec![NRun {
                start: 0,
                len: r.seq.len(),
                slot: 0,
            }]
        }
    } else {
        n_runs_for_seq(&r.seq)
    };
    let total_n: usize = runs.iter().map(|run| run.len).sum();
    let mut counts: Vec<[u32; 4]> = vec![[0u32; 4]; total_n];
    let mut contig_bp = 0u64;
    let mut mapped = 0usize;
    let mut extras: Vec<(Vec<u8>, f64, TargetPlacement)> = Vec::new();
    for (c, cov_mean) in &contigs {
        contig_bp += c.len() as u64;
        let (hits, place) = project_contig(c, r, &idx, &runs, &mut counts, p);
        if hits > 0 {
            mapped += 1;
            if let Some((start, flip, anchors)) = place {
                extras.push((
                    c.clone(),
                    *cov_mean,
                    TargetPlacement {
                        qstart: 0,
                        contig: 0,
                        start,
                        len: c.len(),
                        flip,
                        anchors,
                        source: PlacementSource::Dna,
                    },
                ));
            }
        }
    }
    if mapped == 0 {
        return (
            0,
            contig_bp,
            Vec::new(),
            Vec::new(),
            if collect_candidates {
                Some(Vec::new())
            } else {
                None
            },
        );
    }
    let refseq = &refs[r.def.seqid_idx].seq;
    let rstart = r.def.start.max(0) as usize;
    let mut fills: Vec<(usize, u8)> = Vec::new();
    let mut cand = if collect_candidates {
        Some(vec![0u8; r.seq.len()])
    } else {
        None
    };
    for run in &runs {
        for kk in 0..run.len {
            let off = run.start + kk;
            let c = &counts[run.slot + kk];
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
            let base = base_of(chosen);
            if let Some(cv) = cand.as_mut() {
                cv[off] = base;
            }
            if r.seq[off] == b'N' {
                fills.push((off, base));
            }
        }
    }
    (contigs.len(), contig_bp, fills, extras, cand)
}

fn bin_path(dir: &Path, b: usize) -> PathBuf {
    dir.join(format!("bin_{b:02}.dat"))
}

static LOCAL_ASM_WORKDIR_SEQ: AtomicU64 = AtomicU64::new(0);

/// 只删除程序自己创建的唯一 workdir；随后尝试删除空的 caller 根目录。
/// 根目录若非空（如 sentinel/输入 reads）remove_dir 会失败而保留，绝不递归删除。
struct OwnedWorkDir {
    dir: PathBuf,
    base: PathBuf,
}
impl Drop for OwnedWorkDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
        let _ = fs::remove_dir(&self.base);
    }
}

fn fresh_work_dir(base: &Path) -> std::io::Result<PathBuf> {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let seq = LOCAL_ASM_WORKDIR_SEQ.fetch_add(1, Ordering::Relaxed);
    let dir = base.join(format!("work_{}_{}_{}", std::process::id(), nanos, seq));
    fs::create_dir_all(&dir)?;
    Ok(dir)
}

/// 分箱 bin 记录：`[u32 rid][u32 len|flags][payload]`。
/// 常态 payload 为 2-bit 打包碱基（A/C/G/T=0..3，4 bp/byte，体积 1/4）；
/// 含非 ACGT 字符时置高位的 RAW 标志并回退原始字节（逐字节无损）。
const BIN_RAW_FLAG: u32 = 1 << 31;

#[inline]
fn bin_pack_base(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 流式读取一个分箱 bin，并严格拒绝截断/越界 rid。
fn read_bin(path: &Path, nregions: usize) -> Result<FxHashMap<u32, Vec<Vec<u8>>>, CommonError> {
    let file = File::open(path)?;
    let mut r = BufReader::with_capacity(1 << 20, file);
    let mut groups: FxHashMap<u32, Vec<Vec<u8>>> = FxHashMap::default();
    loop {
        let mut hdr = [0u8; 8];
        let n = r.read(&mut hdr[..1])?;
        if n == 0 {
            break;
        }
        r.read_exact(&mut hdr[1..])?;
        let rid = u32::from_le_bytes([hdr[0], hdr[1], hdr[2], hdr[3]]);
        let lf = u32::from_le_bytes([hdr[4], hdr[5], hdr[6], hdr[7]]);
        let raw = (lf & BIN_RAW_FLAG) != 0;
        let len = (lf & !BIN_RAW_FLAG) as usize;
        if rid as usize >= nregions {
            return Err(CommonError::Param(format!(
                "bin region 索引越界: rid={rid} nregions={nregions}"
            )));
        }
        let mut seq = vec![0u8; len];
        if raw {
            r.read_exact(&mut seq)?;
        } else {
            let nbytes = len.div_ceil(4);
            let mut packed = vec![0u8; nbytes];
            r.read_exact(&mut packed)?;
            const DEC: [u8; 4] = [b'A', b'C', b'G', b'T'];
            for (i, b) in seq.iter_mut().enumerate() {
                let code = (packed[i / 4] >> ((i % 4) * 2)) & 3;
                *b = DEC[code as usize];
            }
        }
        groups.entry(rid).or_default().push(seq);
    }
    Ok(groups)
}

fn write_read(w: &mut BufWriter<File>, rid: u32, seq: &[u8]) -> std::io::Result<()> {
    let len = seq.len();
    let packed_len = len.div_ceil(4);
    let mut stack = [0u8; 512];
    let mut heap: Vec<u8> = Vec::new();
    let buf: &mut [u8] = if packed_len <= stack.len() {
        &mut stack[..packed_len]
    } else {
        heap.resize(packed_len, 0);
        &mut heap[..]
    };
    let mut packable = true;
    for (i, &b) in seq.iter().enumerate() {
        match bin_pack_base(b) {
            Some(code) => buf[i / 4] |= code << ((i % 4) * 2),
            None => {
                packable = false;
                break;
            }
        }
    }
    w.write_all(&rid.to_le_bytes())?;
    if packable {
        w.write_all(&(len as u32).to_le_bytes())?;
        w.write_all(buf)
    } else {
        w.write_all(&((len as u32) | BIN_RAW_FLAG).to_le_bytes())?;
        w.write_all(seq)
    }
}

fn write_pair(
    writers: &mut [BufWriter<File>],
    st: &mut LocalAsmStats,
    rid: u32,
    a: &[u8],
    b: &[u8],
    k: usize,
) -> std::io::Result<()> {
    let bin = rid as usize % NBINS;
    if a.len() >= k {
        write_read(&mut writers[bin], rid, a)?;
        st.reads_binned += 1;
    }
    if b.len() >= k {
        write_read(&mut writers[bin], rid, b)?;
        st.reads_binned += 1;
    }
    st.pairs_binned += 1;
    Ok(())
}

/// 对每个 region 做局部组装并填补剩余 N。返回统计。
pub fn local_assemble_regions(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    tmp_dir: &Path,
    p: &LocalAsmParams,
) -> Result<LocalAsmStats, CommonError> {
    let (st, _) = local_assemble_regions_with_evidence(
        regions,
        refs,
        left,
        right,
        seq_type,
        tmp_dir,
        p,
        &[],
    )?;
    Ok(st)
}

/// 同 [`local_assemble_regions`]，额外返回供 ploidy 消费的局部 contig 证据。
#[allow(clippy::too_many_arguments)]
pub fn local_assemble_regions_with_evidence(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    tmp_dir: &Path,
    p: &LocalAsmParams,
    primary: &[Unitig],
) -> Result<(LocalAsmStats, LocalAsmEvidence), CommonError> {
    if regions.is_empty() || left.is_empty() {
        return Ok((LocalAsmStats::default(), LocalAsmEvidence::default()));
    }
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BIN_BATCH);
    let (st, ev, _) = local_assemble_core(
        regions,
        refs,
        tmp_dir,
        p,
        primary,
        |cb| {
            for_each_read(left, right, seq_type, |a, b| {
                batch.push((a.to_vec(), b.to_vec()));
                if batch.len() >= BIN_BATCH {
                    cb(&batch);
                    batch.clear();
                }
            })?;
            if !batch.is_empty() {
                cb(&batch);
                batch.clear();
            }
            Ok(())
        },
        false,
    )?;
    Ok((st, ev))
}

/// 复用计数阶段缓存 reads 的局部组装入口（Ram/Disk 统一流式）。
pub fn local_assemble_regions_cached(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    tmp_dir: &Path,
    p: &LocalAsmParams,
) -> Result<LocalAsmStats, CommonError> {
    let (st, _) =
        local_assemble_regions_cached_with_evidence(regions, refs, cache, tmp_dir, p, &[])?;
    Ok(st)
}

/// 同 [`local_assemble_regions_cached`]，额外返回供 ploidy 消费的局部 contig 证据。
#[allow(clippy::too_many_arguments)]
pub fn local_assemble_regions_cached_with_evidence(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    tmp_dir: &Path,
    p: &LocalAsmParams,
    primary: &[Unitig],
) -> Result<(LocalAsmStats, LocalAsmEvidence), CommonError> {
    if regions.is_empty() || cache.is_empty() {
        return Ok((LocalAsmStats::default(), LocalAsmEvidence::default()));
    }
    let (st, ev, _) = local_assemble_core(
        regions,
        refs,
        tmp_dir,
        p,
        primary,
        |cb| {
            // 分箱为顺序追加，批边界无关
            cache.for_each_batch(BIN_BATCH, |b| cb(b));
            Ok(())
        },
        false,
    )?;
    Ok((st, ev))
}

/// 文件 reads 路径的 local-assembly 候选缓存收集（供 `--phase` 分相复用）。
#[allow(clippy::too_many_arguments)]
pub fn local_assemble_regions_collect(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    left: &[PathBuf],
    right: &[PathBuf],
    seq_type: SeqType,
    tmp_dir: &Path,
    p: &LocalAsmParams,
    primary: &[Unitig],
) -> Result<(LocalAsmStats, LocalAsmCache), CommonError> {
    if regions.is_empty() || left.is_empty() {
        return Ok((LocalAsmStats::default(), LocalAsmCache::default()));
    }
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BIN_BATCH);
    let (st, _ev, cache) = local_assemble_core(
        regions,
        refs,
        tmp_dir,
        p,
        primary,
        |cb| {
            for_each_read(left, right, seq_type, |a, b| {
                batch.push((a.to_vec(), b.to_vec()));
                if batch.len() >= BIN_BATCH {
                    cb(&batch);
                    batch.clear();
                }
            })?;
            if !batch.is_empty() {
                cb(&batch);
            }
            Ok(())
        },
        true,
    )?;
    Ok((st, cache.unwrap_or_default()))
}

/// 复用计数阶段缓存 reads，收集 local-assembly 候选缓存（供 `--phase` 分相复用）。
#[allow(clippy::too_many_arguments)]
pub fn local_assemble_regions_cached_collect(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    cache: &ReadCache,
    tmp_dir: &Path,
    p: &LocalAsmParams,
    primary: &[Unitig],
) -> Result<(LocalAsmStats, LocalAsmCache), CommonError> {
    if regions.is_empty() || cache.is_empty() {
        return Ok((LocalAsmStats::default(), LocalAsmCache::default()));
    }
    let (st, _ev, lc) = local_assemble_core(
        regions,
        refs,
        tmp_dir,
        p,
        primary,
        |cb| {
            cache.for_each_batch(BIN_BATCH, |b| cb(b));
            Ok(())
        },
        true,
    )?;
    Ok((st, lc.unwrap_or_default()))
}

fn local_assemble_core(
    regions: &mut [TargetRegion],
    refs: &[RefRecord],
    tmp_dir: &Path,
    p: &LocalAsmParams,
    primary: &[Unitig],
    mut feed: impl FnMut(&mut dyn FnMut(&[ReadPair])) -> Result<(), CommonError>,
    collect_cache: bool,
) -> Result<(LocalAsmStats, LocalAsmEvidence, Option<LocalAsmCache>), CommonError> {
    let mut st = LocalAsmStats::default();
    let mut ev = LocalAsmEvidence::default();
    if regions.is_empty() {
        return Ok((
            st,
            ev,
            Some(LocalAsmCache::default()).filter(|_| collect_cache),
        ));
    }
    let mut cache = collect_cache.then(|| LocalAsmCache {
        cand: vec![Vec::new(); regions.len()],
        binned_reads: vec![0u64; regions.len()],
        ncontig: vec![0u32; regions.len()],
        contig_bp: vec![0u64; regions.len()],
        ..Default::default()
    });
    if p.collect_evidence {
        ev.placements = vec![Vec::new(); regions.len()];
    }
    if p.collect_phase {
        ev.phase_links = vec![Vec::new(); regions.len()];
    }
    let work_dir = fresh_work_dir(tmp_dir)?;
    let _guard = OwnedWorkDir {
        dir: work_dir.clone(),
        base: tmp_dir.to_path_buf(),
    };
    let index = RegionAnchorIndex::build(refs, regions, p.anchor_k);

    // ---- 1) 分箱：按锚定 region 写二进制 ----
    // 锚定是纯函数且是主要 CPU 开销；按批并行计算归属，写盘仍串行（顺序确定）。
    let mut writers: Vec<BufWriter<File>> = (0..NBINS)
        .map(|b| {
            File::create(bin_path(&work_dir, b))
                .map(|f| BufWriter::with_capacity(1 << 20, f))
                .map_err(CommonError::Io)
        })
        .collect::<Result<_, _>>()?;
    let flush_batch = |batch: &[ReadPair],
                       writers: &mut [BufWriter<File>],
                       st: &mut LocalAsmStats|
     -> std::io::Result<()> {
        if batch.is_empty() {
            return Ok(());
        }
        for (_a, b) in batch {
            st.reads_seen += 1;
            if !b.is_empty() {
                st.reads_seen += 1;
            }
        }
        let chunk = (batch.len() / rayon::current_num_threads().max(1)).max(128);
        let parts: Vec<Vec<(Option<u32>, Option<u32>)>> = batch
            .par_chunks(chunk)
            .map(|chunk| {
                let mut hits: Vec<u32> = Vec::with_capacity(32);
                let mut groups: Vec<(u32, usize)> = Vec::with_capacity(8);
                let mut out: Vec<(Option<u32>, Option<u32>)> = Vec::with_capacity(chunk.len());
                for (a, b) in chunk {
                    let ra = index.anchor_region(a.as_slice(), p.stride, &mut hits, &mut groups);
                    let rb = if b.is_empty() {
                        None
                    } else {
                        index.anchor_region(b.as_slice(), p.stride, &mut hits, &mut groups)
                    };
                    out.push((ra, rb));
                }
                out
            })
            .collect();
        let mut k = 0usize;
        for part in parts {
            for (ra, rb) in part {
                let (a, b) = &batch[k];
                k += 1;
                match (ra, rb) {
                    (Some(x), Some(y)) if x == y => {
                        write_pair(writers, st, x, a.as_slice(), b.as_slice(), p.k)?;
                    }
                    (Some(x), Some(y)) => {
                        // 两端落到不同 region（罕见）：各写一份，保证局部组装有 mate。
                        write_pair(writers, st, x, a.as_slice(), b.as_slice(), p.k)?;
                        write_pair(writers, st, y, b.as_slice(), a.as_slice(), p.k)?;
                    }
                    (Some(x), None) => write_pair(writers, st, x, a.as_slice(), b.as_slice(), p.k)?,
                    (None, Some(y)) => write_pair(writers, st, y, b.as_slice(), a.as_slice(), p.k)?,
                    (None, None) => {}
                }
            }
        }
        Ok(())
    };
    let mut werr: Option<std::io::Error> = None;
    feed(&mut |batch| {
        if werr.is_none() {
            if let Err(e) = flush_batch(batch, &mut writers, &mut st) {
                werr = Some(e);
            }
        }
    })?;
    if let Some(e) = werr {
        return Err(e.into());
    }
    for w in &mut writers {
        w.flush()?;
    }
    drop(writers);

    // ---- 2) 逐 bin 组装 ----
    let mut phase_regions = 0usize;
    let mut phase_links = 0usize;
    for b in 0..NBINS {
        let path = bin_path(&work_dir, b);
        let groups = read_bin(&path, regions.len())?;
        let _ = fs::remove_file(&path);
        if let Some(c) = cache.as_mut() {
            for (rid, reads) in &groups {
                c.binned_reads[*rid as usize] = reads.len() as u64;
            }
        }

        let mut items: Vec<(u32, Vec<Vec<u8>>)> = groups
            .into_iter()
            .filter(|(rid, reads)| {
                let r = &regions[*rid as usize];
                reads.len() >= p.min_reads
                    && (p.collect_evidence || collect_cache || r.seq.contains(&b'N'))
            })
            .collect();
        items.sort_unstable_by_key(|(rid, _)| *rid);
        if items.is_empty() {
            continue;
        }
        // collect_cache 为分相复用额外组装无 N region；统计仍按原 had-N 口径。
        if collect_cache && !p.collect_evidence {
            st.regions_attempted += items
                .iter()
                .filter(|(rid, _)| regions[*rid as usize].seq.contains(&b'N'))
                .count();
        } else {
            st.regions_attempted += items.len();
        }
        let results: Vec<RegionAsmOut> = items
            .into_par_iter()
            .map(|(rid, reads)| {
                let rid = rid as usize;
                let mut reads = reads;
                let skipped = if reads.len() > p.max_reads {
                    let step = reads.len().div_ceil(p.max_reads).max(1);
                    reads = reads.into_iter().step_by(step).collect();
                    true
                } else {
                    false
                };
                let r = &regions[rid];
                let (ncontig, cbp, fills, extras, cand) =
                    assemble_region(r, refs, &reads, p, collect_cache);
                let plinks = if p.collect_phase {
                    collect_read_phase_links(r, primary, &reads)
                } else {
                    Vec::new()
                };
                (
                    rid as u32, ncontig, cbp, fills, skipped, extras, plinks, cand,
                )
            })
            .collect();
        for (rid, ncontig, cbp, fills, skipped, extras, plinks, cand) in results {
            let rid = rid as usize;
            // collect_evidence 会额外跑无 N 的区域（仅给 ploidy 多取局部 contig）；
            // 统计只记原本有 N 的局部组装工作，保证 summary 与无 ploidy 轨一致。
            let had_n = regions[rid].seq.contains(&b'N');
            if let Some(c) = cache.as_mut() {
                c.ncontig[rid] = ncontig as u32;
                c.contig_bp[rid] = cbp;
                if let Some(cv) = cand {
                    c.cand[rid] = cv;
                }
            }
            if skipped && had_n {
                st.skipped_big += 1;
            }
            if ncontig > 0 && had_n {
                st.regions_with_contigs += 1;
                st.contigs += ncontig;
                st.contig_bp += cbp;
            }
            if p.collect_evidence && !ev.placements.is_empty() {
                for (seq, cov_mean, mut pl) in extras {
                    let n_kmers = seq.len().saturating_sub(p.k - 1);
                    let cov_u = cov_mean.round().clamp(0.0, u16::MAX as f64) as u16;
                    pl.contig = ev.unitigs.len();
                    ev.unitigs.push(crate::types::Unitig {
                        seq,
                        cov_min: cov_u,
                        cov_mean,
                        cov_max: cov_u,
                        n_kmers,
                        lonely_left: false,
                        lonely_right: false,
                        bucket: 0,
                    });
                    ev.placements[rid].push(pl);
                }
            }
            if p.collect_phase && !ev.phase_links.is_empty() {
                if !plinks.is_empty() {
                    phase_regions += 1;
                    phase_links += plinks.len();
                }
                ev.phase_links[rid] = plinks;
            }
            if !fills.is_empty() {
                st.regions_filled += 1;
                st.filled_positions += fills.len() as u64;
                let r = &mut regions[rid];
                for (off, base) in fills {
                    r.seq[off] = base;
                }
                r.covered = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
            }
        }
    }
    if p.collect_phase {
        eprintln!(
            "[reseq2gene] 相位连锁: regions_with_links={} links={}",
            phase_regions, phase_links
        );
    }
    if let Some(c) = cache.as_mut() {
        c.reads_seen = st.reads_seen;
        c.reads_binned = st.reads_binned;
        c.pairs_binned = st.pairs_binned;
    }
    Ok((st, ev, cache))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::target::RegionDef;

    fn rand_seq(n: usize, mut seed: u64) -> Vec<u8> {
        let mut out = Vec::with_capacity(n);
        for _ in 0..n {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            out.push(b"ACGT"[((seed >> 33) & 3) as usize]);
        }
        out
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

    fn test_dir(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("reseq-localasm-{name}-{}", std::process::id()))
    }

    #[test]
    fn assembles_long_gap_from_local_reads() {
        let refseq = rand_seq(1000, 5);
        let mut rseq = refseq.clone();
        for b in &mut rseq[400..700] {
            *b = b'N';
        }
        // 150 bp reads，每 10 bp 一条，覆盖整个区间（~15x）。
        let reads: Vec<Vec<u8>> = (0..=refseq.len() - 150)
            .step_by(10)
            .map(|s| refseq[s..s + 150].to_vec())
            .collect();

        let dir = test_dir("gap");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);

        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut regions = vec![region(&refseq, rseq)];
        let p = LocalAsmParams {
            min_reads: 10,
            ..Default::default()
        };
        let st = local_assemble_regions(
            &mut regions,
            &refs,
            &[fq],
            &[],
            SeqType::Fq,
            &dir.join("bins"),
            &p,
        )
        .unwrap();

        assert_eq!(regions[0].seq[400..700], refseq[400..700]);
        assert!(st.filled_positions >= 300, "stats={st:?}");
        assert!(st.contigs > 0 && st.contig_bp >= 900, "stats={st:?}");
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn read_bin_streams_and_rejects_truncated_or_bad_rid() {
        let dir = test_dir("read_bin");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let good = dir.join("good.bin");
        {
            let mut w = BufWriter::new(File::create(&good).unwrap());
            write_read(&mut w, 0, b"ACGT").unwrap();
            write_read(&mut w, 0, b"ACNT").unwrap();
            w.flush().unwrap();
        }
        let groups = read_bin(&good, 1).unwrap();
        assert_eq!(
            groups.get(&0).unwrap(),
            &vec![b"ACGT".to_vec(), b"ACNT".to_vec()]
        );

        let truncated = dir.join("truncated.bin");
        {
            let mut w = BufWriter::new(File::create(&truncated).unwrap());
            w.write_all(&0u32.to_le_bytes()).unwrap();
            w.write_all(&100u32.to_le_bytes()).unwrap();
            w.write_all(&[0u8]).unwrap();
            w.flush().unwrap();
        }
        assert!(read_bin(&truncated, 1).is_err());

        let bad_rid = dir.join("bad_rid.bin");
        {
            let mut w = BufWriter::new(File::create(&bad_rid).unwrap());
            write_read(&mut w, 9, b"ACGT").unwrap();
            w.flush().unwrap();
        }
        assert!(read_bin(&bad_rid, 1).is_err());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn tmp_dir_is_preserved_and_only_owned_workdir_is_removed() {
        let refseq = rand_seq(600, 13);
        let mut rseq = refseq.clone();
        for b in &mut rseq[250..350] {
            *b = b'N';
        }
        let reads: Vec<Vec<u8>> = (0..50)
            .step_by(10)
            .map(|s| refseq[s..s + 150].to_vec())
            .collect();
        let dir = test_dir("tmpdir_safety");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);
        let sentinel = dir.join("sentinel.txt");
        fs::write(&sentinel, b"keep").unwrap();
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut regions = vec![region(&refseq, rseq)];
        let p = LocalAsmParams {
            min_reads: 1,
            ..Default::default()
        };
        // tmp_dir 就是输入 reads 所在目录；旧实现会 remove_dir_all 删除它。
        let _ = local_assemble_regions(
            &mut regions,
            &refs,
            &[fq.clone()],
            &[],
            SeqType::Fq,
            &dir,
            &p,
        );
        assert!(sentinel.exists(), "caller tmp_dir must not be removed");
        assert!(fq.exists(), "input reads must not be removed");
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn leaves_gap_untouched_without_reads() {
        let refseq = rand_seq(600, 9);
        let mut rseq = refseq.clone();
        for b in &mut rseq[250..350] {
            *b = b'N';
        }
        // reads 只覆盖前 200 bp，缺口处无任何 read。
        let reads: Vec<Vec<u8>> = (0..50)
            .step_by(10)
            .map(|s| refseq[s..s + 150].to_vec())
            .collect();

        let dir = test_dir("noreads");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);

        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut regions = vec![region(&refseq, rseq)];
        let p = LocalAsmParams {
            min_reads: 5,
            ..Default::default()
        };
        let st = local_assemble_regions(
            &mut regions,
            &refs,
            &[fq],
            &[],
            SeqType::Fq,
            &dir.join("bins"),
            &p,
        )
        .unwrap();

        assert!(regions[0].seq[250..350].iter().all(|&b| b == b'N'));
        assert_eq!(st.filled_positions, 0, "stats={st:?}");
        let _ = fs::remove_dir_all(&dir);
    }
    #[test]
    fn collect_evidence_keeps_fills_and_exposes_placements() {
        let refseq = rand_seq(1000, 15);
        let mut rseq = refseq.clone();
        for b in &mut rseq[300..700] {
            *b = b'N';
        }
        let reads: Vec<Vec<u8>> = (0..=refseq.len() - 150)
            .step_by(8)
            .map(|s| refseq[s..s + 150].to_vec())
            .collect();
        let dir = test_dir("evidence");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        write_fastq(&fq, &reads);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let mut r_on = vec![region(&refseq, rseq.clone())];
        let mut r_off = vec![region(&refseq, rseq)];
        let p_off = LocalAsmParams {
            min_reads: 10,
            ..Default::default()
        };
        let p_on = LocalAsmParams {
            min_reads: 10,
            collect_evidence: true,
            ..Default::default()
        };
        let st_off = local_assemble_regions(
            &mut r_off,
            &refs,
            std::slice::from_ref(&fq),
            &[],
            SeqType::Fq,
            &dir.join("bins_off"),
            &p_off,
        )
        .unwrap();
        let (st_on, ev) = local_assemble_regions_with_evidence(
            &mut r_on,
            &refs,
            &[fq],
            &[],
            SeqType::Fq,
            &dir.join("bins_on"),
            &p_on,
            &[],
        )
        .unwrap();
        assert_eq!(r_on[0].seq, r_off[0].seq);
        assert_eq!(st_on.filled_positions, st_off.filled_positions);
        assert!(!ev.unitigs.is_empty(), "evidence must be collected");
        assert_eq!(ev.placements.len(), 1);
        assert!(!ev.placements[0].is_empty());
        assert!(ev.unitigs.iter().all(|u| u.cov_mean > 0.0));
        assert!(ev.placements[0]
            .iter()
            .all(|pl| pl.contig < ev.unitigs.len() && pl.source == PlacementSource::Dna));
        let _ = fs::remove_dir_all(&dir);
    }
    #[test]
    fn collects_read_phase_links_from_contained_placements() {
        let seq1 = rand_seq(60, 101);
        let seq2 = rand_seq(60, 103);
        let refseq = rand_seq(220, 105);
        let mut r = region(&refseq, vec![b'N'; 220]);
        let mk = |contig: usize, start: i64, len: usize| TargetPlacement {
            qstart: 0,
            contig,
            start,
            len,
            flip: false,
            anchors: 2,
            source: PlacementSource::Dna,
        };
        r.placements = vec![mk(0, 0, 60), mk(1, 140, 60)];
        let mk_u = |seq: Vec<u8>| crate::types::Unitig {
            n_kmers: seq.len().saturating_sub(24),
            seq,
            cov_min: 2,
            cov_mean: 2.0,
            cov_max: 2,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        };
        let primary = vec![mk_u(seq1.clone()), mk_u(seq2.clone())];
        let mut read = Vec::new();
        read.extend_from_slice(&seq1);
        read.extend_from_slice(&[b'G'; 40]);
        read.extend_from_slice(&seq2);
        let links = collect_read_phase_links(&r, &primary, &[read]);
        assert_eq!(links, vec![(0, 1)]);
        // 只包含一条 placement 的 read 不产生连锁。
        let one = seq1.clone();
        assert!(collect_read_phase_links(&r, &primary, &[one]).is_empty());
        // 部分重叠（read 只覆盖两条 placement 的端部各 >=40bp）也连边。
        let mut part = Vec::new();
        part.extend_from_slice(&seq1[20..]);
        part.extend_from_slice(&seq2);
        let links2 = collect_read_phase_links(&r, &primary, &[part]);
        assert_eq!(links2, vec![(0, 1)]);
        // 反向互补 read 同样识别（跨越两条 placement 端部）。
        let mut part_rc = Vec::new();
        part_rc.extend_from_slice(&seq2[..50]);
        part_rc.extend_from_slice(&seq1[10..]);
        let rc = revcomp_seq(&part_rc);
        let links3 = collect_read_phase_links(&r, &primary, &[rc]);
        assert_eq!(links3, vec![(0, 1)]);
    }
}

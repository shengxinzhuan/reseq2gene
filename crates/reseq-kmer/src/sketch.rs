//! `--count-backend sketch`：Bloom 门控的单遍 solid-only 计数。
//!
//! 与 `counter::count_pairs_cached` 相同的广播 worker 拓扑；唯一区别是每个
//! worker 在计数前过一层 [`BloomGate`]：首两次出现只推进门控状态，第三
//! 次（含）起才进该 worker 私有的精确表（初值 3，后续 +1）。distinct
//! 错误单例从不进表 → 表大小由 solid 数决定（实测数据 ≈1.49B → 3.7亿）。
//!
//! 语义边界（相对全量精确表）：solid 集合外新增 ≈fp² 的键、少数 solid 键
//! 计数 +1——详见 [`crate::bf`] 模块头。仅在内存受限（--max-mem 逼出或
//! 显式指定）时启用；精确复现基线请保持默认 memory 后端。

use std::path::PathBuf;
use std::sync::mpsc::{channel, sync_channel, Receiver, SyncSender};
use std::sync::Arc;

use reseq_common::error::CommonError;

use crate::bf::{BloomGate, Gate};
use crate::counter::{
    shard_of, CachedReads, CompactCounter, CountConfig, Msg, PackedChunk, ReadCache,
    ReadCacheMode, ReadPair, ShardedCounter, BATCH_SEQS, CHANNEL_BOUND, MAX_SHARDS,
};
use crate::counter::{read_pairs, DiskCacheWriter};
use crate::kmer::for_each_kmer;

/// 广播 worker 组：与 ShardWorkers 同构，外加 worker 私有 BloomGate。
struct SketchWorkers {
    senders: Vec<SyncSender<Msg>>,
    handles: Vec<std::thread::JoinHandle<()>>,
    res_rx: Receiver<Vec<Option<CompactCounter>>>,
    n: usize,
    nshard: usize,
}

impl SketchWorkers {
    fn new(n: usize, k: usize, bf_fp: f64, est_distinct: usize) -> Self {
        // 固定 64 分片：与历史 cpu64 基线分片布局一致，使计数表键序与 --cpu 无关。
        let nshard = 64usize.min(MAX_SHARDS);
        // worker 数超过 shard 数时，高编号 worker 不会负责任何 shard，
        // 但仍会枚举全部 reads/k-mers；裁到 shard 数可避免空转，结果不变。
        let n = n.min(nshard);
        let shift = if nshard <= 1 {
            0
        } else {
            64 - nshard.trailing_zeros()
        };
        let mask = nshard.saturating_sub(1);
        // 每个 worker 只门控自己 shard 子集的键：期望 distinct ≈ 全量/n
        let per_worker = (est_distinct / n.max(1)).max(1 << 16);
        let (res_tx, res_rx) = channel::<Vec<Option<CompactCounter>>>();
        let mut senders = Vec::with_capacity(n);
        let mut handles = Vec::with_capacity(n);
        for w in 0..n {
            let (tx, rx) = sync_channel::<Msg>(CHANNEL_BOUND);
            senders.push(tx);
            let res_tx = res_tx.clone();
            handles.push(std::thread::spawn(move || {
                let mut locals: Vec<Option<CompactCounter>> =
                    (0..nshard).map(|_| None).collect();
                let mut gate = BloomGate::new(per_worker, bf_fp);
                while let Ok(msg) = rx.recv() {
                    match msg {
                        Msg::Batch(b) => {
                            for (s1, s2) in b.iter() {
                                for seq in [s1.as_slice(), s2.as_slice()] {
                                    for_each_kmer(seq, k, |x| {
                                        let s = shard_of(x, shift, mask);
                                        if s % n != w {
                                            return;
                                        }
                                        if gate.gate(x) == Gate::Promote {
                                            locals[s]
                                                .get_or_insert_with(CompactCounter::new)
                                                .add_promoted(x);
                                        }
                                    });
                                }
                            }
                        }
                        Msg::Finish => break,
                    }
                }
                let _ = res_tx.send(locals);
            }));
        }
        drop(res_tx);
        Self {
            senders,
            handles,
            res_rx,
            n,
            nshard,
        }
    }

    fn send(&self, b: &Arc<Vec<ReadPair>>) -> Result<(), CommonError> {
        for tx in &self.senders {
            tx.send(Msg::Batch(Arc::clone(b)))
                .map_err(|_| CommonError::Param("sketch worker channel closed".into()))?;
        }
        Ok(())
    }

    fn finish(self) -> Result<ShardedCounter, CommonError> {
        for tx in &self.senders {
            let _ = tx.send(Msg::Finish);
        }
        drop(self.senders);
        let mut shards: Vec<Option<CompactCounter>> =
            (0..self.nshard).map(|_| None).collect();
        for _ in 0..self.n {
            let locals = self.res_rx.recv().map_err(|_| {
                CommonError::Param("sketch worker result channel closed".into())
            })?;
            for (s, c) in locals.into_iter().enumerate() {
                if c.is_some() {
                    shards[s] = c;
                }
            }
        }
        for h in self.handles {
            h.join()
                .map_err(|_| CommonError::Param("sketch worker panicked".into()))?;
        }
        Ok(ShardedCounter::from_shards(
            shards
                .into_iter()
                .map(|c| c.unwrap_or_else(CompactCounter::new))
                .collect(),
        ))
    }
}

/// 门控版 `count_pairs_cached`。返回类型与 reads 缓存语义一致；
/// `est_distinct` 用于 Bloom 容量预算（保守估计即可，超额只会推高误判率，
/// 建议传「总 k-mer 出现数」上界）。
pub fn count_pairs_sketch(
    cfg: &CountConfig<'_>,
    left: &[PathBuf],
    right: &[PathBuf],
    mode: &ReadCacheMode,
    bf_fp: f64,
    est_distinct: usize,
) -> Result<(ShardedCounter, Option<ReadCache>), CommonError> {
    if left.len() != right.len() {
        return Err(CommonError::Param(
            "count_pairs_sketch: --left 与 --right 文件数不一致".into(),
        ));
    }
    let n = cfg.threads.max(1);
    let mut dw = match mode {
        ReadCacheMode::Disk(dir) => Some(DiskCacheWriter::create(dir)?),
        _ => None,
    };
    let want_chunks = matches!(mode, ReadCacheMode::Ram);
    let mut chunks: Vec<Arc<PackedChunk>> = Vec::new();
    let mut batch: Vec<ReadPair> = Vec::with_capacity(BATCH_SEQS);
    let mut workers = if n > 1 {
        Some(SketchWorkers::new(n, cfg.k, bf_fp, est_distinct))
    } else {
        None
    };
    let mut single = if n == 1 {
        Some((
            CompactCounter::new(),
            BloomGate::new((est_distinct / n.max(1)).max(1 << 16), bf_fp),
        ))
    } else {
        None
    };

    {
        let mut flush = |batch: &mut Vec<ReadPair>| -> Result<(), CommonError> {
            if batch.is_empty() {
                return Ok(());
            }
            if let Some(w) = dw.as_mut() {
                w.push_batch(batch)?;
            }
            let b = Arc::new(std::mem::take(batch));
            if let Some(ws) = workers.as_mut() {
                ws.send(&b)?;
            } else {
                let (c, gate) = single.as_mut().unwrap();
                for (s1, s2) in b.iter() {
                    for seq in [s1.as_slice(), s2.as_slice()] {
                        for_each_kmer(seq, cfg.k, |x| {
                            if gate.gate(x) == Gate::Promote {
                                c.add_promoted(x);
                            }
                        });
                    }
                }
            }
            if want_chunks {
                chunks.push(PackedChunk::pack(Arc::clone(&b)));
            }
            Ok(())
        };
        read_pairs(left, right, cfg.seq_type, |pair| {
            batch.push(pair);
            if batch.len() >= BATCH_SEQS {
                flush(&mut batch)?;
            }
            Ok(())
        })?;
        flush(&mut batch)?;
    }

    let counter = match workers {
        Some(ws) => ws.finish()?,
        None => {
            let (c, _) = single.take().unwrap();
            ShardedCounter::from_single(c)
        }
    };
    let cache = match mode {
        ReadCacheMode::Ram => Some(ReadCache::Ram(CachedReads::from_packed(chunks))),
        ReadCacheMode::Disk(_) => Some(ReadCache::Disk(dw.take().unwrap().finish()?)),
        ReadCacheMode::None => None,
    };
    Ok((counter, cache))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SeqType;
    use std::io::Write;

    fn write_fq(path: &std::path::Path, seed: u64, reps_split: u64) {
        let mut x = seed;
        let mut f = std::fs::File::create(path).unwrap();
        for r in 0..4000u64 {
            let mut s = String::new();
            for _ in 0..120 {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                s.push(b"ACGT"[(x >> 33) as usize % 4] as char);
            }
            // 前 reps_split 条重复 3 次（solid 候选），其余 1 次（单例）
            let rep = if r < reps_split { 3 } else { 1 };
            for _ in 0..rep {
                writeln!(f, "@r{}\n{}\n+\n{}", r, s, "I".repeat(120)).unwrap();
            }
        }
    }

    /// sketch 与 memory 后端在 sim reads 上 solid(≥3) 集合一致（允许 fp² 级少数差异）。
    #[test]
    fn sketch_solid_set_matches_memory() {
        let dir = std::env::temp_dir().join(format!("rsq_sketch_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let l = dir.join("l.fq");
        let r = dir.join("r.fq");
        write_fq(&l, 7, 2000);
        write_fq(&r, 9, 2000);
        let cfg = CountConfig {
            paths: &[],
            seq_type: SeqType::Fq,
            k: 21,
            threads: 4,
        };
        let (mem, _) =
            crate::counter::count_pairs_cached(&cfg, &[l.clone()], &[r.clone()], &ReadCacheMode::None)
                .unwrap();
        let (sk, _) = count_pairs_sketch(
            &cfg,
            &[l],
            &[r],
            &ReadCacheMode::None,
            0.01,
            2_000_000,
        )
        .unwrap();
        let solids = |c: &ShardedCounter| -> Vec<u64> {
            let mut v: Vec<u64> = c.iter().filter(|(_, n)| *n >= 3).map(|(k, _)| k).collect();
            v.sort_unstable();
            v
        };
        let a = solids(&mem);
        let b = solids(&sk);
        let in_b: std::collections::HashSet<u64> = b.iter().copied().collect();
        let only_a = a.iter().filter(|x| !in_b.contains(x)).count();
        let in_a: std::collections::HashSet<u64> = a.iter().copied().collect();
        let only_b = b.iter().filter(|x| !in_a.contains(x)).count();
        eprintln!(
            "mem_solid={} sk_solid={} onlyA={only_a} onlyB={only_b}",
            a.len(),
            b.len()
        );
        assert!(!a.is_empty());
        // 真 solid（每 solid 键 3×6000×~100 kmers 的出现量）必须基本齐全
        assert!(only_a * 20 < a.len().max(1), "漏失过多 solid: {only_a}/{}", a.len());
        // 假 solid 极少（fp² 预算）
        assert!(only_b * 100 < a.len().max(1), "假 solid 过多: {only_b}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

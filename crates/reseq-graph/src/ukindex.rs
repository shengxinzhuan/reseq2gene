//! 并行构建的"唯一 k-mer → 位置"索引。
//!
//! contig / 参考区的锚定索引都用同一个两遍法：先数每个 canonical k-mer 的
//! 出现次数，再只保留全局唯一的那些作为锚点。真实数据上 k-mer 数量到数亿，
//! 单个计数表会有 GB 级随机访问，串行构建要十几分钟。
//!
//! 这里把两遍都按 hash 分片并行化：
//! 1. 序列分块并行计数（每块一张小表）；
//! 2. 各块按 64 个 shard 拆开，各 shard 并行累加；
//! 3. 再并行扫描序列，唯一 k-mer 直接产出 (canon, 打包位置)；
//! 4. 同样按 shard 拆开，各 shard 并行建表（count==1 保证键不重复）。
//!
//! 查询按同一个 hash 路由到对应 shard，不需要把分片合回单表。

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use reseq_kmer::counter::CompactCounter;
use reseq_kmer::kmer;

const NSHARD: usize = 64;

#[inline]
fn shard_index(key: u64, shift: u32, mask: usize) -> usize {
    ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift) as usize) & mask
}

fn pow2_for(n: usize) -> u32 {
    let mut p = 16u32;
    while (1usize << p) < n + n / 2 && p < 30 {
        p += 1;
    }
    p
}

/// 只读的唯一 k-mer 位置索引（hash 分片）。
pub struct UniqueIndex {
    shards: Vec<FxHashMap<u64, u64>>,
    shift: u32,
}

impl UniqueIndex {
    #[inline]
    pub fn get(&self, canon: u64) -> Option<u64> {
        self.shards[shard_index(canon, self.shift, self.shards.len() - 1)]
            .get(&canon)
            .copied()
    }

    pub fn len(&self) -> usize {
        self.shards.iter().map(|s| s.len()).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// 构建索引。`pack(seq_idx, pos, fwd_is_canonical) -> u64` 把位置打包。
    pub fn build<F>(seqs: &[&[u8]], k: usize, pack: F) -> Self
    where
        F: Fn(usize, usize, bool) -> u64 + Sync,
    {
        let shift = 64 - NSHARD.trailing_zeros();
        let mask = NSHARD - 1;
        if seqs.is_empty() {
            return Self {
                shards: (0..NSHARD).map(|_| FxHashMap::default()).collect(),
                shift,
            };
        }
        let nthreads = rayon::current_num_threads().max(1);
        let chunk = seqs.len().div_ceil(nthreads).max(1);
        let total_kmers: usize = seqs
            .par_iter()
            .map(|s| if s.len() >= k { s.len() - k + 1 } else { 0 })
            .sum();

        // ---- 1. 分块并行计数 ----
        let counts: Vec<CompactCounter> = seqs
            .par_chunks(chunk)
            .map(|chunk_seqs| {
                let mut c = CompactCounter::new();
                for s in chunk_seqs {
                    kmer::for_each_kmer(s, k, |x| c.add(x));
                }
                c
            })
            .collect();

        // ---- 2. 按 shard 拆开并并行累加 ----
        let split: Vec<Vec<Vec<(u64, u16)>>> = counts
            .par_iter()
            .map(|c| {
                let mut v: Vec<Vec<(u64, u16)>> = (0..NSHARD).map(|_| Vec::new()).collect();
                for (key, cnt) in c.iter() {
                    v[shard_index(key, shift, mask)].push((key, cnt));
                }
                v
            })
            .collect();
        drop(counts);

        let est = total_kmers / NSHARD + 1024;
        let pow2 = pow2_for(est);
        let counters: Vec<CompactCounter> = (0..NSHARD)
            .into_par_iter()
            .map(|s| {
                let mut c = CompactCounter::with_capacity_pow2(pow2);
                for part in &split {
                    for &(key, cnt) in &part[s] {
                        c.add_n(key, cnt);
                    }
                }
                c
            })
            .collect();
        drop(split);

        // ---- 3. 并行扫描：只收全局唯一的 k-mer ----
        let counter_get =
            |canon: u64| -> Option<u16> { counters[shard_index(canon, shift, mask)].get(canon) };
        let pairs: Vec<Vec<(u64, u64)>> = seqs
            .par_chunks(chunk)
            .enumerate()
            .map(|(ci, chunk_seqs)| {
                let base = ci * chunk;
                let mut out: Vec<(u64, u64)> = Vec::new();
                for (si, s) in chunk_seqs.iter().enumerate() {
                    let idx = base + si;
                    kmer::for_each_kmer_pos(s, k, |pos, canon, rev| {
                        if counter_get(canon) == Some(1) {
                            out.push((canon, pack(idx, pos, rev)));
                        }
                    });
                }
                out
            })
            .collect();
        drop(counters);

        // ---- 4. 按 shard 建表（唯一性保证无重复键） ----
        let split: Vec<Vec<Vec<(u64, u64)>>> = pairs
            .par_iter()
            .map(|p| {
                let mut v: Vec<Vec<(u64, u64)>> = (0..NSHARD).map(|_| Vec::new()).collect();
                for &(key, loc) in p {
                    v[shard_index(key, shift, mask)].push((key, loc));
                }
                v
            })
            .collect();
        drop(pairs);

        let shards: Vec<FxHashMap<u64, u64>> = (0..NSHARD)
            .into_par_iter()
            .map(|s| {
                let n: usize = split.iter().map(|p| p[s].len()).sum();
                let mut m = FxHashMap::with_capacity_and_hasher(n, Default::default());
                for part in &split {
                    for &(key, loc) in &part[s] {
                        m.insert(key, loc);
                    }
                }
                m
            })
            .collect();

        Self { shards, shift }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn unique_kmers_only_and_positions_roundtrip() {
        let seq = b"ACGTTGCA";
        let k = 3usize;
        let mut cnt: HashMap<u64, usize> = HashMap::new();
        for i in 0..=seq.len() - k {
            let f = kmer::encode(&seq[i..i + k]).unwrap();
            *cnt.entry(kmer::canonical(f, k)).or_insert(0) += 1;
        }
        let idx = UniqueIndex::build(&[seq.as_slice()], k, |_, pos, rev| {
            ((pos as u64) << 1) | rev as u64
        });
        let mut unique = 0;
        for i in 0..=seq.len() - k {
            let f = kmer::encode(&seq[i..i + k]).unwrap();
            let c = kmer::canonical(f, k);
            if cnt[&c] == 1 {
                unique += 1;
                let loc = idx.get(c).unwrap();
                assert_eq!((loc >> 1) as usize, i);
                assert_eq!(loc & 1 == 1, f > kmer::revcomp(f, k));
            } else {
                assert!(idx.get(c).is_none(), "重复 k-mer 不应成为锚点");
            }
        }
        assert_eq!(idx.len(), unique);
    }

    #[test]
    fn repeated_kmer_is_not_an_anchor() {
        let s = vec![b"ACGACGTT".as_slice()];
        let idx = UniqueIndex::build(&s, 3, |_, pos, _| pos as u64);
        let acg = kmer::canonical(kmer::encode(b"ACG").unwrap(), 3);
        // ACG / CGT 的 canonical 相同，窗口里共出现 3 次
        assert!(idx.get(acg).is_none(), "ACG/CGT 出现三次，不应成为锚点");
        let gtt = kmer::canonical(kmer::encode(b"GTT").unwrap(), 3);
        assert!(idx.get(gtt).is_some());
    }

    #[test]
    fn two_sequences_shared_kmer_excluded() {
        let s = vec![b"ACGTAA".as_slice(), b"ACGTTT".as_slice()];
        let idx = UniqueIndex::build(&s, 4, |si, pos, _| ((si as u64) << 8) | pos as u64);
        // ACGT 在两条序列里各一次 → 全局 count=2
        let acgt = kmer::canonical(kmer::encode(b"ACGT").unwrap(), 4);
        assert!(idx.get(acgt).is_none());
        // CGTA 只在第一条 → 唯一，且位置是第一条的 1 号窗口
        let cgta = kmer::canonical(kmer::encode(b"CGTA").unwrap(), 4);
        assert_eq!(idx.get(cgta).unwrap(), 1);
    }
}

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

use reseq_kmer::counter::CompactCounter;
use reseq_kmer::kmer;

const NSHARD: usize = 64;
const EMPTY: u64 = u64::MAX;

#[derive(Clone, Copy)]
struct Slot {
    key: u64,
    val: u64,
}

struct Shard {
    slots: Vec<Slot>,
}

#[inline]
fn key_hash(key: u64) -> u64 {
    let mut x = key;
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

#[inline]
fn shard_index(key: u64, shift: u32, mask: usize) -> usize {
    ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift) as usize) & mask
}

#[inline]
fn shard_of_hash(h: u64, shift: u32, mask: usize) -> usize {
    ((h >> shift) as usize) & mask
}

#[inline]
fn fast_range(h: u64, len: usize) -> usize {
    // top 6 bits of h 已用于选 shard；旋转后让桶位用独立的低位混合比特，
    // 避免条件在固定 shard 前缀上产生大量同桶碰撞。
    let hh = h.rotate_left(32);
    ((hh as u128 * len as u128) >> 64) as usize
}

fn pow2_for(n: usize) -> u32 {
    let mut p = 16u32;
    while (1usize << p) < n + n / 2 && p < 30 {
        p += 1;
    }
    p
}

impl Shard {
    #[inline]
    fn get(&self, key: u64, h: u64) -> Option<u64> {
        let len = self.slots.len();
        if len == 0 {
            return None;
        }
        let mut i = fast_range(h, len);
        loop {
            let s = unsafe { self.slots.get_unchecked(i) };
            if s.key == key {
                return Some(s.val);
            }
            if s.key == EMPTY {
                return None;
            }
            i += 1;
            if i == len {
                i = 0;
            }
        }
    }

    #[inline]
    fn insert(&mut self, key: u64, val: u64, h: u64) {
        let len = self.slots.len();
        if len == 0 {
            return;
        }
        let mut i = fast_range(h, len);
        loop {
            let s = unsafe { self.slots.get_unchecked_mut(i) };
            if s.key == EMPTY {
                *s = Slot { key, val };
                return;
            }
            if s.key == key {
                s.val = val;
                return;
            }
            i += 1;
            if i == len {
                i = 0;
            }
        }
    }
}

/// 只读的唯一 k-mer 位置索引（hash 分片 + 紧凑线性探测表）。
pub struct UniqueIndex {
    shards: Vec<Shard>,
    shift: u32,
    mask: usize,
}

impl UniqueIndex {
    #[inline]
    pub fn get(&self, canon: u64) -> Option<u64> {
        let h = key_hash(canon);
        let si = shard_of_hash(h, self.shift, self.mask);
        self.shards[si].get(canon, h)
    }

    /// 批量查询前预取首选槽（软件流水隐藏随机 DRAM 延迟）。
    #[inline]
    pub fn prefetch(&self, canon: u64) {
        self.prefetch_hashed(key_hash(canon));
    }

    #[inline]
    pub fn prefetch_hashed(&self, h: u64) {
        let si = shard_of_hash(h, self.shift, self.mask);
        let len = self.shards[si].slots.len();
        if len == 0 {
            return;
        }
        let i = fast_range(h, len);
        #[cfg(target_arch = "x86_64")]
        unsafe {
            std::arch::x86_64::_mm_prefetch(
                self.shards[si].slots.as_ptr().add(i) as *const i8,
                std::arch::x86_64::_MM_HINT_T0,
            );
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = i;
    }

    #[inline]
    pub fn get_hashed(&self, canon: u64, h: u64) -> Option<u64> {
        let si = shard_of_hash(h, self.shift, self.mask);
        self.shards[si].get(canon, h)
    }

    #[inline]
    pub fn hash_key(canon: u64) -> u64 {
        key_hash(canon)
    }

    pub fn len(&self) -> usize {
        self.shards
            .iter()
            .map(|s| s.slots.iter().filter(|x| x.key != EMPTY).count())
            .sum()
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
                shards: (0..NSHARD).map(|_| Shard { slots: Vec::new() }).collect(),
                shift,
                mask,
            };
        }
        let nthreads = rayon::current_num_threads().max(1);
        let chunk = seqs.len().div_ceil(nthreads).max(1);
        let total_kmers: usize = seqs
            .par_iter()
            .map(|s| if s.len() >= k { s.len() - k + 1 } else { 0 })
            .sum();

        // ---- 1. 分块并行计数 ----
        // 按 chunk 的 k-mer 窗口数预分配最终容量：避免计数中多次 2× grow
        // 重哈希（每 chunk 上千万键）；唯一键数 ≤ 窗口数，容量只多不少。
        let counts: Vec<CompactCounter> = seqs
            .par_chunks(chunk)
            .map(|chunk_seqs| {
                let windows: usize = chunk_seqs
                    .iter()
                    .map(|s| if s.len() >= k { s.len() - k + 1 } else { 0 })
                    .sum();
                let pow2 = if windows == 0 { 20 } else { pow2_for(windows) };
                let mut c = CompactCounter::with_capacity_pow2(pow2);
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
                let cap = c.len() / NSHARD + 16;
                let mut v: Vec<Vec<(u64, u16)>> = (0..NSHARD)
                    .map(|_| Vec::with_capacity(cap))
                    .collect();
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

        // ---- 3. 并行扫描：只收全局唯一 k-mer，直接按 shard 分桶（免二次拆分）----
        let counter_get =
            |canon: u64| -> Option<u16> { counters[shard_index(canon, shift, mask)].get(canon) };
        let scan_chunk = chunk.min(seqs.len().div_ceil(nthreads * 4).max(1));
        let pairs_by_shard: Vec<Vec<Vec<(u64, u64)>>> = seqs
            .par_chunks(scan_chunk)
            .enumerate()
            .map(|(ci, chunk_seqs)| {
                let base = ci * scan_chunk;
                let windows: usize = chunk_seqs
                    .iter()
                    .map(|s| if s.len() >= k { s.len() - k + 1 } else { 0 })
                    .sum();
                let cap = windows / NSHARD + 64;
                let mut out: Vec<Vec<(u64, u64)>> =
                    (0..NSHARD).map(|_| Vec::with_capacity(cap)).collect();
                const QBATCH: usize = 16;
                let mut bcanon = [0u64; QBATCH];
                let mut bpos = [0u32; QBATCH];
                let mut brev = [false; QBATCH];
                let mut bn = 0usize;
                for (si, s) in chunk_seqs.iter().enumerate() {
                    let idx = base + si;
                    let mut flush = |idx: usize, cs: &[u64], ps: &[u32], rs: &[bool]| {
                        for &c in cs {
                            counters[shard_index(c, shift, mask)].prefetch(c);
                        }
                        for j in 0..cs.len() {
                            let c = cs[j];
                            if counter_get(c) == Some(1) {
                                let loc = pack(idx, ps[j] as usize, rs[j]);
                                out[shard_of_hash(key_hash(c), shift, mask)].push((c, loc));
                            }
                        }
                    };
                    kmer::for_each_kmer_pos(s, k, |pos, canon, rev| {
                        bcanon[bn] = canon;
                        bpos[bn] = pos as u32;
                        brev[bn] = rev;
                        bn += 1;
                        if bn == QBATCH {
                            flush(idx, &bcanon[..bn], &bpos[..bn], &brev[..bn]);
                            bn = 0;
                        }
                    });
                    if bn > 0 {
                        flush(idx, &bcanon[..bn], &bpos[..bn], &brev[..bn]);
                        bn = 0;
                    }
                }
                out
            })
            .collect();
        drop(counters);

        // ---- 4. 按 shard 建表（唯一性保证无重复键） ----
        let shards: Vec<Shard> = (0..NSHARD)
            .into_par_iter()
            .map(|s| {
                let n: usize = pairs_by_shard.iter().map(|p| p[s].len()).sum();
                let cap = if n == 0 { 0 } else { n + n / 3 + 1 };
                let mut sh = Shard {
                    slots: vec![Slot { key: EMPTY, val: 0 }; cap],
                };
                for part in &pairs_by_shard {
                    for &(key, loc) in &part[s] {
                        sh.insert(key, loc, key_hash(key));
                    }
                }
                sh
            })
            .collect();

        Self { shards, shift, mask }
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
    fn empty_index_lookups_and_large_unique_roundtrip() {
        let empty: UniqueIndex = UniqueIndex::build::<fn(usize, usize, bool) -> u64>(&[], 5, |_, p, _| p as u64);
        assert!(empty.is_empty());
        assert_eq!(empty.len(), 0);
        assert_eq!(empty.get(123), None);
        empty.prefetch(123);

        // 随机 DNA 序列上按 naive 计数筛选唯一 k-mer，与索引全量对拍。
        let mut x = 0x1234_5678_9abc_def0u64;
        let seq: Vec<u8> = (0..6000)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[((x >> 33) as usize) & 3]
            })
            .collect();
        let k = 9usize;
        let mut cnt: HashMap<u64, usize> = HashMap::new();
        for i in 0..=seq.len() - k {
            let f = kmer::encode(&seq[i..i + k]).unwrap();
            *cnt.entry(kmer::canonical(f, k)).or_insert(0) += 1;
        }
        let idx = UniqueIndex::build(&[seq.as_slice()], k, |_, pos, rev| {
            ((pos as u64) << 1) | u64::from(rev)
        });
        let mut uniq = 0usize;
        for i in 0..=seq.len() - k {
            let f = kmer::encode(&seq[i..i + k]).unwrap();
            let c = kmer::canonical(f, k);
            let want = cnt[&c] == 1;
            let got = idx.get(c);
            assert_eq!(got.is_some(), want);
            if want {
                uniq += 1;
                assert_eq!(got.unwrap(), ((i as u64) << 1) | u64::from(f > kmer::revcomp(f, k)));
                let h = UniqueIndex::hash_key(c);
                assert_eq!(idx.get_hashed(c, h), got);
                idx.prefetch_hashed(h);
            }
        }
        assert_eq!(idx.len(), uniq);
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

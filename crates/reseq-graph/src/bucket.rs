//! 分桶压缩路径（BCALM2/Bifrost 架构的 P1 实现）：
//! minimizer 分桶 → 桶内 unitig 压缩 → **全局度数校验切分** → Reunite。
//!
//! 与直接路径的等价性保证：桶内压缩后，逐条序列用全局计数表按
//! `out_degree(cur)==1 && in_degree(next)==1` 谓词切分（与直接构建同谓词），
//! Reunite 只按同一谓词拼接。因此最终 unitig 集合与直接路径严格一致
//! （等价性由单测锁定；桶数 1/64/4096 结果不变）。
//!
//! 说明：P1 的计数前端是内存 compact 表（front-end A），因此"全局校验"零额外
//! 成本；真正的有界内存分桶计数（front-end B，KMC 式前缀分桶）在 P3 接入，
//! 届时将改用 BCALM2 的 m-compactable + doubled-kmer 规则替代全局校验。

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use reseq_kmer::kmer;

use crate::builder::{
    build_unitigs_for_bucket, extend_allowed, ori_window, revcomp_seq, split_at_branches,
    KmerLookup, SolidView,
};
use crate::types::Unitig;

pub struct BucketParams {
    pub k: usize,
    /// minimizer 长度 ℓ（逻辑桶数 ≈ 4^ℓ）。
    pub minimizer_len: usize,
    pub min_cov: u16,
}

/// 分桶路径入口：返回与直接路径等价的 unitig 集合。
pub fn build_unitigs_bucketed<C: KmerLookup + Sync>(counter: &C, p: &BucketParams) -> Vec<Unitig> {
    assert!(p.minimizer_len >= 1 && p.minimizer_len <= p.k);
    let view = SolidView {
        inner: counter,
        min_cov: p.min_cov,
    };

    // ---- 1) 按 minimizer 分组（逻辑桶） ----
    let mut recs: Vec<(u64, u64, u16)> = counter
        .iter_counts()
        .filter(|(_, c)| *c >= p.min_cov)
        .map(|(key, c)| {
            let s = kmer::decode(key, p.k);
            let m = kmer::minimizer(&s, p.minimizer_len, false).unwrap_or(0);
            (m, key, c)
        })
        .collect();
    recs.sort_unstable();

    let mut runs: Vec<(u64, Vec<(u64, u16)>)> = Vec::new();
    for (m, key, c) in recs {
        match runs.last_mut() {
            Some((last_m, items)) if *last_m == m => items.push((key, c)),
            _ => runs.push((m, vec![(key, c)])),
        }
    }

    // ---- 2) 桶内压缩 + 全局校验切分（并行） ----
    let pieces: Vec<Unitig> = runs
        .par_iter()
        .flat_map_iter(|(m, items)| {
            let map: FxHashMap<u64, u16> = items.iter().copied().collect();
            let raw = build_unitigs_for_bucket(&map, p.k);
            let mut out: Vec<Unitig> = Vec::new();
            for u in raw {
                for sub in split_at_branches(&view, p.k, &u.seq) {
                    if sub.len() < p.k {
                        continue;
                    }
                    let (mn, mean, mx, nk) = stats_of_seq(&view, p.k, &sub);
                    out.push(Unitig {
                        seq: sub,
                        cov_min: mn,
                        cov_mean: mean,
                        cov_max: mx,
                        n_kmers: nk,
                        lonely_left: true,
                        lonely_right: true,
                        bucket: *m as u32,
                    });
                }
            }
            out.into_iter()
        })
        .collect();

    // ---- 3) Reunite ----
    reunite(pieces, &view, p.k)
}

fn stats_of_seq<L: KmerLookup>(lookup: &L, k: usize, seq: &[u8]) -> (u16, f64, u16, usize) {
    let mut mn = u16::MAX;
    let mut mx = 0u16;
    let mut sum = 0u64;
    let mut n = 0usize;
    kmer::for_each_kmer(seq, k, |x| {
        let c = lookup.get(x).unwrap_or(0);
        mn = mn.min(c);
        mx = mx.max(c);
        sum += c as u64;
        n += 1;
    });
    let mn = if n == 0 { 0 } else { mn };
    let mean = if n == 0 { 0.0 } else { sum as f64 / n as f64 };
    (mn, mean, mx, n)
}

/// 两条有向序列在边界处能否拼接（与直接构建同一延伸谓词）。
fn join_ok<L: KmerLookup>(lookup: &L, k: usize, a: &[u8], b: &[u8]) -> bool {
    let kk = k.saturating_sub(1);
    if kk == 0 || a.len() < k || b.len() < k {
        return a.len() >= k && b.len() >= k;
    }
    if a[a.len() - kk..] != b[..kk] {
        return false;
    }
    let oa = match ori_window(&a[a.len() - k..], k) {
        Some(x) => x,
        None => return false,
    };
    let base = match kmer::base_to_int(b[k - 1]) {
        Some(x) => x,
        None => return false,
    };
    let ob = ori_window(&b[..k], k).unwrap();
    match extend_allowed(lookup, k, oa, base) {
        Some(t) => t == ob,
        None => false,
    }
}

fn reunite<C: KmerLookup>(pieces: Vec<Unitig>, view: &SolidView<'_, C>, k: usize) -> Vec<Unitig> {
    let kk = k.saturating_sub(1);
    // 防御性去重（同序列只留一份）
    let mut seen: FxHashSet<Vec<u8>> = FxHashSet::default();
    let ps: Vec<Unitig> = pieces
        .into_iter()
        .filter(|u| seen.insert(u.seq.clone()))
        .collect();
    let n = ps.len();
    if n == 0 {
        return Vec::new();
    }
    if kk == 0 {
        return ps;
    }

    // 左边界（用于向右延伸）：正常朝向 prefix；翻转朝向 rc(suffix)
    let mut left_map: FxHashMap<Vec<u8>, Vec<(usize, bool)>> = FxHashMap::default();
    // 右边界（用于向左延伸）：正常朝向 suffix；翻转朝向 rc(prefix)
    let mut right_map: FxHashMap<Vec<u8>, Vec<(usize, bool)>> = FxHashMap::default();
    for (i, u) in ps.iter().enumerate() {
        let pre = u.seq[..kk].to_vec();
        let suf = u.seq[u.seq.len() - kk..].to_vec();
        left_map.entry(pre.clone()).or_default().push((i, false));
        left_map
            .entry(revcomp_seq(&suf))
            .or_default()
            .push((i, true));
        right_map.entry(suf).or_default().push((i, false));
        right_map
            .entry(revcomp_seq(&pre))
            .or_default()
            .push((i, true));
    }

    let mut used = vec![false; n];
    let mut result: Vec<Unitig> = Vec::new();
    let mut emitted: FxHashSet<Vec<u8>> = FxHashSet::default();

    for i in 0..n {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mut s = ps[i].seq.clone();

        // 向右延伸
        loop {
            if s.len() < kk {
                break;
            }
            let r = s[s.len() - kk..].to_vec();
            let cands = unique_candidate(&left_map, &r, &used);
            let Some((j, flip)) = cands else { break };
            let b = if flip {
                revcomp_seq(&ps[j].seq)
            } else {
                ps[j].seq.clone()
            };
            if !join_ok(view, k, &s, &b) {
                break;
            }
            s.extend_from_slice(&b[kk..]);
            used[j] = true;
        }

        // 向左延伸
        loop {
            let l = s[..kk].to_vec();
            let cands = unique_candidate(&right_map, &l, &used);
            let Some((j, flip)) = cands else { break };
            let a = if flip {
                revcomp_seq(&ps[j].seq)
            } else {
                ps[j].seq.clone()
            };
            if !join_ok(view, k, &a, &s) {
                break;
            }
            let mut ns = a[..a.len() - kk].to_vec();
            ns.extend_from_slice(&s);
            s = ns;
            used[j] = true;
        }

        // canonical 朝向 + 统计重算
        let rc = revcomp_seq(&s);
        if rc < s {
            s = rc;
        }
        if !emitted.insert(s.clone()) {
            continue;
        }
        let (mn, mean, mx, nk) = stats_of_seq(view, k, &s);
        result.push(Unitig {
            seq: s,
            cov_min: mn,
            cov_mean: mean,
            cov_max: mx,
            n_kmers: nk,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        });
    }
    result
}

fn unique_candidate(
    map: &FxHashMap<Vec<u8>, Vec<(usize, bool)>>,
    key: &[u8],
    used: &[bool],
) -> Option<(usize, bool)> {
    let list = map.get(key)?;
    let mut found: Option<(usize, bool)> = None;
    let mut count = 0usize;
    for &(j, flip) in list {
        if used[j] {
            continue;
        }
        // 同一 piece 的两个朝向条目去重
        if let Some((j0, _)) = found {
            if j0 == j {
                continue;
            }
        }
        found = Some((j, flip));
        count += 1;
        if count > 1 {
            return None; // 歧义 → 不拼接
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builder::build_unitigs;
    use reseq_kmer::counter::CompactCounter;

    fn lcg(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x >> 33
        }
    }

    fn make_counter(seqs: &[Vec<u8>], k: usize) -> CompactCounter {
        let mut c = CompactCounter::with_capacity_pow2(10);
        for s in seqs {
            kmer::for_each_kmer(s, k, |x| c.add(x));
        }
        c
    }

    fn sorted_seqs(v: Vec<Unitig>) -> Vec<Vec<u8>> {
        let mut s: Vec<Vec<u8>> = v.into_iter().map(|u| u.seq).collect();
        s.sort();
        s.dedup();
        s
    }

    #[test]
    fn bucket_matches_direct_on_random_data() {
        for &k in &[5usize, 7, 9] {
            for seed in 0..12u64 {
                let mut rng = lcg(seed.wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(k as u64));
                let mut genome: Vec<u8> = (0..90).map(|_| b"ACGT"[rng() as usize % 4]).collect();
                let repeat: Vec<u8> = (0..10).map(|_| b"ACGT"[rng() as usize % 4]).collect();
                genome.extend_from_slice(&repeat);
                genome.extend((0..15).map(|_| b"ACGT"[rng() as usize % 4]));
                genome.extend_from_slice(&repeat);
                genome.extend((0..25).map(|_| b"ACGT"[rng() as usize % 4]));
                let mut seqs = vec![genome.clone()];
                for _ in 0..5 {
                    let mut m = genome.clone();
                    let pos = rng() as usize % m.len();
                    m[pos] = b"ACGT"[rng() as usize % 4];
                    seqs.push(m);
                }
                let counter = make_counter(&seqs, k);
                let direct = sorted_seqs(build_unitigs(&counter, k));
                for &ml in &[1usize, 2, 3] {
                    if ml > k {
                        continue;
                    }
                    let b = build_unitigs_bucketed(
                        &counter,
                        &BucketParams {
                            k,
                            minimizer_len: ml,
                            min_cov: 1,
                        },
                    );
                    assert_eq!(
                        sorted_seqs(b),
                        direct,
                        "k={k} seed={seed} minimizer_len={ml}"
                    );
                }
            }
        }
    }

    #[test]
    fn bucket_count_invariance() {
        // 同一数据在小 minimizer（桶少）与大 minimizer（桶多）下输出一致
        let k = 7;
        let mut rng = lcg(12345);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[rng() as usize % 4]).collect();
        let counter = make_counter(&[genome], k);
        let direct = sorted_seqs(build_unitigs(&counter, k));
        for ml in [1usize, 2, 4, 6, 7] {
            let b = build_unitigs_bucketed(
                &counter,
                &BucketParams {
                    k,
                    minimizer_len: ml,
                    min_cov: 1,
                },
            );
            assert_eq!(sorted_seqs(b), direct, "minimizer_len={ml}");
        }
    }
}

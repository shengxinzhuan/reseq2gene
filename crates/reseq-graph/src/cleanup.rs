//! 图清理：短 tip 剪除、测序错误型 bubble 合并。
//!
//! 在 unitig 集合（已最大化）上工作，边界为 (k-1)-mer：
//! - tip: 一端边界在最全 unitig 边界集合（含反向互补）中唯一出现（死端），
//!   且长度 < min_tip_len 的 unitig 整体移除。
//! - bubble: 两条 unitig 共享同一左边界且同一右边界（同朝向），
//!   长度差 < bubble_len 且覆盖度比 ≥ 2 时，移除低覆盖的一条。
//!   （保守：只处理同朝向；含反向互补的泡留待后续版本。）
//!
//! 边界键用 (长度, 2-bit 编码) 打包成 u128：k ≤ 31 时 2(k-1) ≤ 60 bit，
//! 不再为每个端点分配 `Vec<u8>`。bubble 分组用并行排序代替
//! `HashMap<(键,键), Vec<索引>>`（16M unitig 时后者会产生上千万次小分配）。

use std::collections::HashMap;

use rayon::prelude::*;

use reseq_kmer::kmer;

use crate::types::Unitig;

pub struct CleanupParams {
    pub k: usize,
    /// tip 长度阈值（bp）。
    pub min_tip_len: usize,
    /// bubble 分支长度差阈值（bp）。
    pub bubble_len: usize,
    /// 是否执行 tip / bubble（便于单测分别验证）。
    pub do_tips: bool,
    pub do_bubbles: bool,
}

impl CleanupParams {
    pub fn defaults(k: usize) -> Self {
        Self {
            k,
            min_tip_len: (2 * k + 1).max(51),
            bubble_len: (3 * k).max(100),
            do_tips: true,
            do_bubbles: true,
        }
    }
}

/// 边界 k-mer 键：(长度 << 64) | 2-bit 编码。长度信息让短 unitig 的边界
/// 不会与"补 A"后的长 k-mer 撞键。
#[inline]
fn boundary_key(seq: &[u8]) -> u128 {
    debug_assert!(seq.len() <= 30, "boundary longer than 30 bp");
    let mut v = 0u64;
    for &c in seq {
        v = (v << 2) | kmer::base_to_int(c).unwrap_or(0) as u64;
    }
    ((seq.len() as u128) << 64) | v as u128
}

#[inline]
fn boundary_rc(key: u128) -> u128 {
    let len = (key >> 64) as usize;
    let code = key as u64;
    ((len as u128) << 64) | kmer::revcomp(code, len) as u128
}

#[inline]
fn boundary_fold(key: u128) -> u128 {
    let rc = boundary_rc(key);
    if rc < key {
        rc
    } else {
        key
    }
}

#[inline]
fn left_boundary(u: &Unitig, k: usize) -> u128 {
    let kk = k.saturating_sub(1);
    boundary_key(&u.seq[..kk.min(u.seq.len())])
}

#[inline]
fn right_boundary(u: &Unitig, k: usize) -> u128 {
    let kk = k.saturating_sub(1);
    if u.seq.len() <= kk {
        boundary_key(&u.seq)
    } else {
        boundary_key(&u.seq[u.seq.len() - kk..])
    }
}

/// 统计每个 (k-1)-mer 边界出现次数（同时计入反向互补，用于死端判定）。
fn boundary_counts(unitigs: &[Unitig], k: usize) -> HashMap<u128, usize> {
    let mut m: HashMap<u128, usize> = HashMap::with_capacity(unitigs.len() * 2);
    for u in unitigs {
        *m.entry(boundary_fold(left_boundary(u, k))).or_insert(0) += 1;
        *m.entry(boundary_fold(right_boundary(u, k))).or_insert(0) += 1;
    }
    m
}

/// 返回清理后的 unitig 列表；被删除的 tip/bubble 不保留。
pub fn cleanup(unitigs: Vec<Unitig>, p: &CleanupParams) -> Vec<Unitig> {
    let mut cur = unitigs;
    if p.do_tips {
        cur = remove_tips(cur, p);
    }
    if p.do_bubbles {
        cur = merge_bubbles(cur, p);
    }
    cur
}

fn remove_tips(unitigs: Vec<Unitig>, p: &CleanupParams) -> Vec<Unitig> {
    let counts = boundary_counts(&unitigs, p.k);
    let mut keep = Vec::with_capacity(unitigs.len());
    for u in unitigs {
        let lb = boundary_fold(left_boundary(&u, p.k));
        let rb = boundary_fold(right_boundary(&u, p.k));
        let dead_left = counts.get(&lb).copied().unwrap_or(0) <= 1;
        let dead_right = counts.get(&rb).copied().unwrap_or(0) <= 1;
        let is_short = u.seq.len() < p.min_tip_len;
        if is_short && (dead_left || dead_right) {
            continue; // 短死端 → 视为 tip 丢弃
        }
        keep.push(u);
    }
    keep
}

fn merge_bubbles(unitigs: Vec<Unitig>, p: &CleanupParams) -> Vec<Unitig> {
    // (左边界, 右边界) 同朝向分组；并行排序后扫描连续同键段，
    // 避免 HashMap<键, Vec<索引>> 的千万次小分配。
    let mut rows: Vec<((u128, u128), u32)> = unitigs
        .par_iter()
        .enumerate()
        .map(|(i, u)| ((left_boundary(u, p.k), right_boundary(u, p.k)), i as u32))
        .collect();
    rows.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));

    let mut drop = vec![false; unitigs.len()];
    let mut s = 0usize;
    while s < rows.len() {
        let key = rows[s].0;
        let mut e = s + 1;
        while e < rows.len() && rows[e].0 == key {
            e += 1;
        }
        if e - s >= 2 {
            // 按覆盖度降序；低覆盖且长度接近高覆盖的分支判为测序错误泡
            let mut idxs: Vec<usize> = rows[s..e].iter().map(|r| r.1 as usize).collect();
            idxs.sort_by(|&a, &b| {
                unitigs[b]
                    .cov_mean
                    .partial_cmp(&unitigs[a].cov_mean)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.cmp(&b))
            });
            let best = idxs[0];
            for &j in &idxs[1..] {
                let len_diff = (unitigs[j].seq.len() as i64 - unitigs[best].seq.len() as i64).abs();
                let cov_ratio = if unitigs[j].cov_mean > 0.0 {
                    unitigs[best].cov_mean / unitigs[j].cov_mean
                } else {
                    f64::INFINITY
                };
                if len_diff < p.bubble_len as i64 && cov_ratio >= 2.0 {
                    drop[j] = true;
                }
            }
        }
        s = e;
    }
    unitigs
        .into_iter()
        .enumerate()
        .filter(|(i, _)| !drop[*i])
        .map(|(_, u)| u)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn u(seq: &[u8], cov: f64, k: usize) -> Unitig {
        let n_kmers = seq.len().saturating_sub(k) + 1;
        Unitig {
            seq: seq.to_vec(),
            cov_min: cov as u16,
            cov_mean: cov,
            cov_max: cov as u16,
            n_kmers,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    #[test]
    fn short_dead_end_removed() {
        let k = 4;
        // 主 contig A + 从中间伸出的短死端 B（共享片段）
        let main = u(b"AACCGGTTAACCGGTT", 10.0, k);
        let tip = u(b"GGTTAA", 2.0, k); // 6bp < min_tip_len(>=51 默认) → 移除
        let out = cleanup(
            vec![main, tip],
            &CleanupParams {
                k,
                min_tip_len: 10,
                bubble_len: 20,
                do_tips: true,
                do_bubbles: false,
            },
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].seq, b"AACCGGTTAACCGGTT");
    }

    #[test]
    fn bubble_lower_coverage_removed() {
        let k = 4;
        // 两条分支共享相同左右边界，长度差 < bubble_len，覆盖比 10 vs 2
        let a = u(b"ACGTAAAAGGCC", 10.0, k);
        let b = u(b"ACGTCCCCGGCC", 2.0, k);
        let out = cleanup(
            vec![a.clone(), b],
            &CleanupParams {
                k,
                min_tip_len: 1,
                bubble_len: 50,
                do_tips: false,
                do_bubbles: true,
            },
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].cov_mean, 10.0);
    }

    #[test]
    fn similar_coverage_bubble_kept() {
        let k = 4;
        let a = u(b"ACGTAAAAGGCC", 10.0, k);
        let b = u(b"ACGTCCCCGGCC", 9.0, k); // 覆盖比 1.1 < 2 → 保留（可能真重复）
        let out = cleanup(
            vec![a, b],
            &CleanupParams {
                k,
                min_tip_len: 1,
                bubble_len: 50,
                do_tips: false,
                do_bubbles: true,
            },
        );
        assert_eq!(out.len(), 2);
    }
}

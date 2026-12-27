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
/// 泛型于载体：无账本路径喂 `&[Unitig]`，账本路径喂 `&[(usize, Unitig)]`。
fn boundary_counts<'a>(
    us: impl Iterator<Item = &'a Unitig>,
    n: usize,
    k: usize,
) -> HashMap<u128, usize> {
    let mut m: HashMap<u128, usize> = HashMap::with_capacity(n * 2);
    for u in us {
        *m.entry(boundary_fold(left_boundary(u, k))).or_insert(0) += 1;
        *m.entry(boundary_fold(right_boundary(u, k))).or_insert(0) += 1;
    }
    m
}

/// 坟场账本里一条被删记录的判由。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GraveReason {
    /// 短且左端死端（两端都死时记 Left，判序确定）。
    TipLeft,
    /// 短且仅右端死端。
    TipRight,
    /// bubble 败者：泡边界（左, 右）与胜者的输入下标。
    BubbleLost {
        left: u128,
        right: u128,
        winner: usize,
    },
}

impl GraveReason {
    /// 账本排序用的类别序（TipLeft < TipRight < BubbleLost）。
    pub fn rank(self) -> u8 {
        match self {
            GraveReason::TipLeft => 0,
            GraveReason::TipRight => 1,
            GraveReason::BubbleLost { .. } => 2,
        }
    }
    pub fn as_str(self) -> &'static str {
        match self {
            GraveReason::TipLeft => "tip_left",
            GraveReason::TipRight => "tip_right",
            GraveReason::BubbleLost { .. } => "bubble_lost",
        }
    }
}

/// 一条被 cleanup 删除的记录：unitig 本体 + 在**进入 cleanup 时的原始下标**
/// （tip 阶段与 bubble 阶段共用同一套原始下标，可跨阶段对账）。
#[derive(Debug, Clone)]
pub struct GraveEntry {
    pub unitig: Unitig,
    pub input_idx: usize,
    pub reason: GraveReason,
}

/// 坟场：cleanup 的全部败者，账本序 =（判由类别, 原始下标）。
/// 默认路径不读它（`cleanup` 薄包装直接丢弃）；`--pan-graph-assist` 用它做
/// 延迟裁决（见 `panassist`）。
#[derive(Debug, Clone, Default)]
pub struct Graveyard {
    pub entries: Vec<GraveEntry>,
}

/// 返回清理后的 unitig 列表；被删除的 tip/bubble 不保留
/// （需要账本请用 [`cleanup_with_ledger`]）。
pub fn cleanup(unitigs: Vec<Unitig>, p: &CleanupParams) -> Vec<Unitig> {
    cleanup_with_ledger(unitigs, p).0
}

/// 与 [`cleanup`] 完全同判决，但把每个败者连同判收入坟场账本。
/// 两阶段都保持输入序，因此幸存者序与 `cleanup` 逐元素一致（由构造保证
/// 默认路径逐字节不变）。
pub fn cleanup_with_ledger(unitigs: Vec<Unitig>, p: &CleanupParams) -> (Vec<Unitig>, Graveyard) {
    let mut cur: Vec<(usize, Unitig)> = unitigs.into_iter().enumerate().collect();
    let mut graves: Vec<GraveEntry> = Vec::new();
    if p.do_tips {
        remove_tips_ledger(&mut cur, p, &mut graves);
    }
    if p.do_bubbles {
        merge_bubbles_ledger(&mut cur, p, &mut graves);
    }
    cur.sort_unstable_by_key(|(i, _)| *i);
    graves.sort_unstable_by_key(|g| (g.reason.rank(), g.input_idx));
    (
        cur.into_iter().map(|(_, u)| u).collect(),
        Graveyard { entries: graves },
    )
}

fn remove_tips_ledger(
    cur: &mut Vec<(usize, Unitig)>,
    p: &CleanupParams,
    graves: &mut Vec<GraveEntry>,
) {
    let counts = boundary_counts(cur.iter().map(|(_, u)| u), cur.len(), p.k);
    let mut keep = Vec::with_capacity(cur.len());
    let mine = std::mem::take(cur);
    // 按原序逐个判（与旧 remove_tips 相同的短路顺序），死者入坟场。
    for (i, u) in mine {
        let lb = boundary_fold(left_boundary(&u, p.k));
        let rb = boundary_fold(right_boundary(&u, p.k));
        let dead_left = counts.get(&lb).copied().unwrap_or(0) <= 1;
        let dead_right = counts.get(&rb).copied().unwrap_or(0) <= 1;
        let is_short = u.seq.len() < p.min_tip_len;
        if is_short && (dead_left || dead_right) {
            // 两端都死记 Left（判序确定）
            let reason = if dead_left {
                GraveReason::TipLeft
            } else {
                GraveReason::TipRight
            };
            graves.push(GraveEntry {
                unitig: u,
                input_idx: i,
                reason,
            });
            continue; // 短死端 → 入坟场
        }
        keep.push((i, u));
    }
    *cur = keep;
}

fn merge_bubbles_ledger(
    cur: &mut Vec<(usize, Unitig)>,
    p: &CleanupParams,
    graves: &mut Vec<GraveEntry>,
) {
    let unitigs = std::mem::take(cur);
    // (左边界, 右边界) 同朝向分组；并行排序后扫描连续同键段，
    // 避免 HashMap<键, Vec<索引>> 的千万次小分配。
    let mut rows: Vec<((u128, u128), u32)> = unitigs
        .par_iter()
        .enumerate()
        .map(|(i, (_, u))| ((left_boundary(u, p.k), right_boundary(u, p.k)), i as u32))
        .collect();
    rows.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));

    // 败者判因与 drop 同下标（stage-local），避免事后线性查找。
    let mut drop = vec![false; unitigs.len()];
    let mut why: Vec<Option<GraveReason>> = vec![None; unitigs.len()];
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
                    .1
                    .cov_mean
                    .partial_cmp(&unitigs[a].1.cov_mean)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.cmp(&b))
            });
            let best = idxs[0];
            for &j in &idxs[1..] {
                let len_diff =
                    (unitigs[j].1.seq.len() as i64 - unitigs[best].1.seq.len() as i64).abs();
                let cov_ratio = if unitigs[j].1.cov_mean > 0.0 {
                    unitigs[best].1.cov_mean / unitigs[j].1.cov_mean
                } else {
                    f64::INFINITY
                };
                if len_diff < p.bubble_len as i64 && cov_ratio >= 2.0 {
                    drop[j] = true;
                    why[j] = Some(GraveReason::BubbleLost {
                        left: key.0,
                        right: key.1,
                        winner: unitigs[best].0,
                    });
                }
            }
        }
        s = e;
    }
    let mut keep = Vec::with_capacity(unitigs.len());
    for (((i, u), dead), reason) in unitigs.into_iter().zip(drop).zip(why) {
        if dead {
            graves.push(GraveEntry {
                unitig: u,
                input_idx: i,
                reason: reason.expect("dropped bubble member carries a reason"),
            });
        } else {
            keep.push((i, u));
        }
    }
    *cur = keep;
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

    fn p(k: usize, tips: bool, bubbles: bool) -> CleanupParams {
        CleanupParams {
            k,
            min_tip_len: 10,
            bubble_len: 50,
            do_tips: tips,
            do_bubbles: bubbles,
        }
    }

    /// 账本 = 无账本路径的删除集，逐条一致；幸存者序一致；bubble 败者记的
    /// winner 用**进入 cleanup 时的原始下标**（tips 先删过也不串位）。
    #[test]
    fn ledger_equals_removed_set_with_original_indices() {
        let k = 4;
        let input: Vec<Unitig> = vec![
            u(b"AACCGGTTAACCGGTT", 10.0, k), // 0 主干（保留）
            u(b"GGTTAA", 2.0, k),            // 1 短 tip → TipLeft/Right
            u(b"ACGTAAAAGGCC", 10.0, k),     // 2 bubble 胜者（保留）
            u(b"ACGTCCCCGGCC", 2.0, k),      // 3 bubble 败者
            u(b"TTGG", 1.0, k),              // 4 短且两端皆死 → TipLeft
        ];
        let plain = cleanup(input.clone(), &p(k, true, true));
        let (led_out, gy) = cleanup_with_ledger(input.clone(), &p(k, true, true));
        assert_eq!(plain.len(), led_out.len());
        for (a, b) in plain.iter().zip(led_out.iter()) {
            assert_eq!(a.seq, b.seq);
        }
        assert_eq!(gy.entries.len(), input.len() - plain.len());
        let by_orig = |i: usize| gy.entries.iter().find(|g| g.input_idx == i).unwrap();
        // tip（单死端）与双死端：reason 分别是 TipLeft/TipRight 之一与 TipLeft
        assert!(matches!(
            by_orig(1).reason,
            GraveReason::TipLeft | GraveReason::TipRight
        ));
        assert_eq!(by_orig(4).reason, GraveReason::TipLeft, "两端皆死记 Left");
        // bubble 败者：原始下标 3，winner 是原始下标 2
        let g3 = by_orig(3);
        assert!(matches!(
            g3.reason,
            GraveReason::BubbleLost { winner: 2, .. }
        ));
        // 账本序：按（判由类别, 原始下标）
        for w in gy.entries.windows(2) {
            assert!(
                (w[0].reason.rank(), w[0].input_idx) <= (w[1].reason.rank(), w[1].input_idx),
                "ledger not canonically ordered: {:?} > {:?}",
                w[0],
                w[1]
            );
        }
        // 幸存 + 坟场 = 全集（按 seq 多重集）
        let mut all: Vec<&[u8]> = led_out.iter().map(|x| x.seq.as_slice()).collect();
        all.extend(gy.entries.iter().map(|g| g.unitig.seq.as_slice()));
        all.sort();
        let mut expect: Vec<&[u8]> = input.iter().map(|x| x.seq.as_slice()).collect();
        expect.sort();
        assert_eq!(all, expect);
    }

    /// 只开 tips 时 bubble 败者不记账；只开 bubbles 时 tip 存活——与旧路径一致。
    #[test]
    fn ledger_respects_stage_flags() {
        let k = 4;
        let input = vec![
            u(b"AACCGGTTAACCGGTT", 10.0, k),
            u(b"GGTTAA", 2.0, k),
            u(b"ACGTAAAAGGCC", 10.0, k),
            u(b"ACGTCCCCGGCC", 2.0, k),
        ];
        let (o1, g1) = cleanup_with_ledger(input.clone(), &p(k, true, false));
        let o1p = cleanup(input.clone(), &p(k, true, false));
        assert_eq!(o1.len(), o1p.len());
        assert_eq!(g1.entries.len(), input.len() - o1.len());
        assert!(g1.entries.iter().all(|g| g.reason.rank() <= 1));
        let (o2, g2) = cleanup_with_ledger(input.clone(), &p(k, false, true));
        let o2p = cleanup(input, &p(k, false, true));
        assert_eq!(o2.len(), o2p.len());
        assert!(g2.entries.iter().all(|g| g.reason.rank() == 2));
    }
}

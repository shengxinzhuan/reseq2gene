//! `assembly --phase`：F1 / 异源双系类群的 N 路画布互斥分相。
//!
//! 场景：样本是 F1（每 locus 各带一条两系等位，且每系是亲本双单倍型的重组
//! 体）。pan 模式下各参考画布互相"借"证据（xspecies），产物是共识视图；分相
//! 视图要的是反面：**每条 contig 的唯一归属**。判据 = 跨画布摆放证据对比：
//! `anchors` 是唯一在所有摆放来源（dna/protein/pe）下都有意义且同进程可比的
//! 分数（同一 `unitigs` 切片索引 = 同一 contig），胜者需领先次者 ≥ margin，
//! 并列或差距不足 → `ambig`（宁可出表不出序列，硬塞必污染）。
//!
//! 归属后的产物由 CLI 侧"过滤 unitigs 重走 run_target_phase"生成（gapfill/
//! local-asm 碱基不进 placement，任何"事后重画"都会漏），本模块只提供：
//! 打分聚合、归属分类、`#phase v1` 契约写出、系谱（lineage）QC。
//!
//! 契约 `#phase v1`（每行 = 一条有摆放证据的 contig，全序）：
//! ```text
//! contig  assignment      ratio  anchors_spA len_spA ...
//! NODE_3  owner:spA       4.20   38  6100  0  0
//! NODE_9  ambig:margin    1.43   22  4100  15 3000
//! ```

use std::io::Write;
use std::path::Path;

use reseq_common::error::CommonError;
use rustc_hash::FxHashMap;

use crate::panloci::LocusMember;
use crate::target::{PlacementSource, TargetResult};

/// 单条 contig 在一个物种画布上的摆放证据合计：(anchors, 摆放长度 bp, 区段数)。
pub type ContigScore = (u64, u64, u32);

/// 按 contig 索引聚合一次抽取结果里所有 placement 的证据分数。
pub fn score_placements(res: &TargetResult) -> FxHashMap<usize, ContigScore> {
    let mut m: FxHashMap<usize, ContigScore> = FxHashMap::default();
    for r in &res.regions {
        for p in &r.placements {
            // phase/pan-ploidy owner 只比较 dna/protein/pe；spliced 只影响
            // presence/列投票，不得进入跨画布 anchors 竞争。
            if p.source == PlacementSource::Spliced {
                continue;
            }
            let e = m.entry(p.contig).or_insert((0, 0, 0));
            e.0 += p.anchors as u64;
            e.1 += p.len as u64;
            e.2 += 1;
        }
    }
    m
}

/// 同 [`score_placements`]，同时计入被 purge 移入快照的 placement——pan 联合
/// 倍性按 owner 过滤时 purged 快照也要参与跨画布 anchors 归属。
pub fn score_all_placements(res: &TargetResult) -> FxHashMap<usize, ContigScore> {
    let mut m = score_placements(res);
    for pp in &res.purge.purged {
        let p = &pp.placement;
        if p.source == PlacementSource::Spliced {
            continue;
        }
        let e = m.entry(p.contig).or_insert((0, 0, 0));
        e.0 += p.anchors as u64;
        e.1 += p.len as u64;
        e.2 += 1;
    }
    m
}

/// 分相二义的原因。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmbigReason {
    /// 头名并列（ratio = 1）
    Tie,
    /// 头名领先但 < margin
    BelowMargin,
}

/// 单条 contig 的分相归属。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaseAssign {
    /// 归属物种索引（`--species` 输入序）
    Owner(usize),
    Ambig(AmbigReason),
    /// 任何画布上都没有摆放证据
    Unplaced,
}

impl PhaseAssign {
    pub fn as_str(&self) -> String {
        match self {
            PhaseAssign::Owner(si) => format!("owner:{si}"),
            PhaseAssign::Ambig(AmbigReason::Tie) => "ambig:tie".into(),
            PhaseAssign::Ambig(AmbigReason::BelowMargin) => "ambig:margin".into(),
            PhaseAssign::Unplaced => "unplaced".into(),
        }
    }
}

/// 头名（并列时取物种输入序在前者，保证确定性）与次高的 anchors 比。
fn best_two(scores: &[u64]) -> (usize, u64, u64) {
    let mut best_i = 0usize;
    let mut best = 0u64;
    let mut second = 0u64;
    for (si, &a) in scores.iter().enumerate() {
        if a > best {
            second = best;
            best = a;
            best_i = si;
        } else if a > second {
            second = a;
        }
    }
    (best_i, best, second)
}

fn classify_scores(scores: &[u64], margin: f64) -> PhaseAssign {
    let (bi, best, second) = best_two(scores);
    if best == 0 {
        PhaseAssign::Unplaced
    } else if second == 0 {
        PhaseAssign::Owner(bi)
    } else if best == second {
        PhaseAssign::Ambig(AmbigReason::Tie)
    } else if (best as f64) < margin * (second as f64) {
        PhaseAssign::Ambig(AmbigReason::BelowMargin)
    } else {
        PhaseAssign::Owner(bi)
    }
}

/// 对每条 contig 依跨画布 anchors 做互斥归属。`per_sp[si]` = 物种 si 的
/// [`score_placements`] 结果；`n_unitigs` = 全局 unitigs 数。
pub fn classify(
    per_sp: &[FxHashMap<usize, ContigScore>],
    n_unitigs: usize,
    margin: f64,
) -> Vec<PhaseAssign> {
    (0..n_unitigs)
        .map(|ci| {
            let scores: Vec<u64> = per_sp
                .iter()
                .map(|m| m.get(&ci).map_or(0, |s| s.0))
                .collect();
            classify_scores(&scores, margin)
        })
        .collect()
}

/// 带系谱的**单调复活**归属：先照旧做逐画布竞争；旧判 `Owner`/`Unplaced`
/// 原样保留，只有旧判 `ambig` 时才用 lineage 做两级复活——先按系汇总
/// anchors 做系间竞争（系间需 margin），再在获胜系内按画布竞争（系内也需
/// margin），两级都过才升级为 `Owner`，否则保持旧 `ambig`（并保留旧原因）。
/// 因此绝不降级旧 owner；未覆盖物种各自视为单元素系；`lineages` 为空时等价
/// [`classify`]。
pub fn classify_with_lineages(
    per_sp: &[FxHashMap<usize, ContigScore>],
    n_unitigs: usize,
    margin: f64,
    lineages: &[(String, Vec<usize>)],
) -> Vec<PhaseAssign> {
    if lineages.is_empty() {
        return classify(per_sp, n_unitigs, margin);
    }
    let mut covered = vec![false; per_sp.len()];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (_, members) in lineages {
        let mut g: Vec<usize> = Vec::new();
        for &si in members {
            if si < per_sp.len() && !covered[si] {
                covered[si] = true;
                g.push(si);
            }
        }
        if !g.is_empty() {
            groups.push(g);
        }
    }
    for (si, cov) in covered.iter().enumerate() {
        if !cov {
            groups.push(vec![si]);
        }
    }
    (0..n_unitigs)
        .map(|ci| {
            let scores: Vec<u64> = per_sp
                .iter()
                .map(|m| m.get(&ci).map_or(0, |s| s.0))
                .collect();
            let base = classify_scores(&scores, margin);
            if matches!(base, PhaseAssign::Owner(_) | PhaseAssign::Unplaced) {
                return base;
            }
            // 仅 ambig 尝试 lineage 两级复活
            let lin_scores: Vec<u64> = groups
                .iter()
                .map(|g| g.iter().map(|&si| scores[si]).sum())
                .collect();
            let (li, lbest, lsecond) = best_two(&lin_scores);
            if lbest == 0 {
                return base;
            }
            if lsecond > 0 && (lbest == lsecond || (lbest as f64) < margin * (lsecond as f64)) {
                return base;
            }
            let members = &groups[li];
            let vals: Vec<u64> = members.iter().map(|&si| scores[si]).collect();
            let (bi, best, second) = best_two(&vals);
            if best == 0 {
                return base;
            }
            if second == 0 || (best > second && (best as f64) >= margin * (second as f64)) {
                PhaseAssign::Owner(members[bi])
            } else {
                base
            }
        })
        .collect()
}

/// [`classify`] 结果的计数画像。
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct PhaseCounts {
    pub owner: usize,
    pub ambig_tie: usize,
    pub ambig_margin: usize,
    pub unplaced: usize,
}

pub fn count(assigns: &[PhaseAssign]) -> PhaseCounts {
    let mut c = PhaseCounts::default();
    for a in assigns {
        match a {
            PhaseAssign::Owner(_) => c.owner += 1,
            PhaseAssign::Ambig(AmbigReason::Tie) => c.ambig_tie += 1,
            PhaseAssign::Ambig(AmbigReason::BelowMargin) => c.ambig_margin += 1,
            PhaseAssign::Unplaced => c.unplaced += 1,
        }
    }
    c
}

pub(crate) fn create_with_parent(path: &Path) -> std::io::Result<std::fs::File> {
    if let Some(p) = path.parent() {
        std::fs::create_dir_all(p)?;
    }
    std::fs::File::create(path)
}

fn ratio_of(scores: &[u64]) -> String {
    let (_, best, second) = best_two(scores);
    if second == 0 {
        "-".into()
    } else {
        format!("{:.2}", best as f64 / second as f64)
    }
}

/// 写 `#phase v1` 契约：只含有摆放证据的 contig（owner + ambig），按索引升序。
pub fn write_phase_tsv(
    path: &Path,
    names: &[String],
    per_sp: &[FxHashMap<usize, ContigScore>],
    assigns: &[PhaseAssign],
    margin: f64,
) -> Result<(), CommonError> {
    let mut w = std::io::BufWriter::new(create_with_parent(path)?);
    writeln!(w, "#phase v1")?;
    writeln!(w, "#margin\t{margin}")?;
    let mut head = String::from("contig\tassignment\tratio");
    for n in names {
        head.push_str(&format!("\tanchors_{n}\tlen_{n}"));
    }
    writeln!(w, "{head}")?;
    // 有证据的 contig 集合 = 各画布键的并（避免遍历全部 unitigs）。
    let mut keys: Vec<usize> = Vec::new();
    for m in per_sp {
        keys.extend(m.keys().copied());
    }
    keys.sort_unstable();
    keys.dedup();
    for ci in keys {
        let scores: Vec<u64> = per_sp.iter().map(|m| m.get(&ci).map_or(0, |s| s.0)).collect();
        let lens: Vec<u64> = per_sp.iter().map(|m| m.get(&ci).map_or(0, |s| s.1)).collect();
        let a = &assigns[ci];
        let mut line = format!("NODE_{}\t{}\t{}", ci + 1, a.as_str(), ratio_of(&scores));
        for si in 0..names.len() {
            line.push_str(&format!("\t{}\t{}", scores[si], lens[si]));
        }
        writeln!(w, "{line}")?;
    }
    w.flush()?;
    Ok(())
}

/// lineage 判定的"命中"阈值：切片覆盖合计 ≥ 该物种成员 span 的 1/10。
/// 邻位 contig 摆放的窗口边缘 bleed（几十 bp）不算携带该位点；真回收
/// （哪怕片段化）远在此上。`covered` 列本体仍报原始值，不受影响。
pub const LINEAGE_HIT_NUM: u64 = 10; // cov * DEN >= span * NUM
pub const LINEAGE_HIT_DEN: u64 = 100;

fn sp_hit(cov: u64, span: u64) -> bool {
    span == 0 || cov * LINEAGE_HIT_DEN >= span * LINEAGE_HIT_NUM
}

/// 一个 locus 在分相切片里的系谱判定：每系命中（[`sp_hit`]）的物种数。
/// 返回 `(每系是否恰好 1, 判定文本，如 "S1 1of2|S2 1of2")`；无 lineage 标注时返回 (true,"")。
pub fn lineage_verdict(covered_by_sp: &[bool], lineages: &[(String, Vec<usize>)]) -> (bool, String) {
    let mut ok = true;
    let mut parts = Vec::with_capacity(lineages.len());
    for (name, members) in lineages {
        let hit = members.iter().filter(|si| covered_by_sp[**si]).count();
        if hit != 1 {
            ok = false;
        }
        parts.push(format!("{name}{}of{}", hit, members.len()));
    }
    (ok, parts.join("|"))
}

/// locus 分相单元格：(物种索引, 成员) → (phase_share 值, 覆盖 bp, 剂量)。
/// 与 pan 总表同签名（CLI 用 dup_share_of 在过滤后的结果上现场构造）。
pub type PhaseCell<'a> = dyn Fn(usize, &LocusMember) -> (String, u64, Option<f64>) + 'a;

/// `out.phase_locus.tsv`：同 `#pan-locus-table v1` 的细胞 + 末尾
/// `lineage` 判定列（无 --phase-lineages 时该列留空；命中按 [`sp_hit`]，
/// covered 列报原始值）。行集与 loci 全量一致。
pub fn write_phase_locus_tsv(
    path: &Path,
    names: &[String],
    loci: &[crate::panloci::PanLocus],
    cell: &PhaseCell<'_>,
    lineages: &[(String, Vec<usize>)],
) -> Result<(usize, usize), CommonError> {
    let mut w = std::io::BufWriter::new(create_with_parent(path)?);
    writeln!(w, "#phase-locus-table v1")?;
    let mut head = String::from("locus_id\tn_species\tn_members\tlineage");
    for n in names {
        head.push_str(&format!("\t{n}:gene\t{n}:share\t{n}:covered"));
    }
    writeln!(w, "{head}")?;
    let (mut ok_n, mut total) = (0usize, 0usize);
    let mut sorted: Vec<&crate::panloci::PanLocus> = loci.iter().collect();
    sorted.sort_by_key(|l| l.id);
    for l in sorted {
        let mut present: Vec<&str> = Vec::new();
        for m in &l.members {
            if !present.contains(&m.species.as_str()) {
                present.push(&m.species);
            }
        }
        // 每物种该 locus 的覆盖合计（任一成员 covered>0 记该物种"中"）。
        let mut covered_sp = vec![false; names.len()];
        let mut cells = Vec::with_capacity(names.len());
        for (si, n) in names.iter().enumerate() {
            let mine: Vec<&LocusMember> = l.members.iter().filter(|m| m.species == *n).collect();
            if mine.is_empty() {
                cells.push("\tMISSING\tabsent\t0".to_string());
                continue;
            }
            let genes = mine.iter().map(|m| m.gene.as_str()).collect::<Vec<_>>().join(",");
            let mut shares = Vec::new();
            let mut cov = 0u64;
            let mut span = 0u64;
            for m in &mine {
                let (sh, cv, _) = cell(si, m);
                shares.push(sh);
                cov += cv;
                span += (m.hi - m.lo).max(0) as u64;
            }
            if sp_hit(cov, span) {
                covered_sp[si] = true;
            }
            cells.push(format!("\t{genes}\t{}\t{cov}", shares.join(",")));
        }
        let (ok, verdict) = lineage_verdict(&covered_sp, lineages);
        total += 1;
        if ok {
            ok_n += 1;
        }
        writeln!(w, "L{}\t{}\t{}\t{verdict}{}", l.id, present.len(), l.members.len(), cells.concat())?;
    }
    w.flush()?;
    Ok((ok_n, total))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(pairs: &[(usize, ContigScore)]) -> FxHashMap<usize, ContigScore> {
        pairs.iter().copied().collect()
    }

    #[test]
    fn classify_with_lineages_resolves_cross_lineage_second() {
        // 画布 A,B 同系；C 单独一系。原 classify 看第二高 C=55 → 100/55<2
        // margin 二义；系间汇总 {A,B}=120 vs {C}=55 ≥2，系内 100/20=5 → owner A。
        let mut per = vec![FxHashMap::default(); 3];
        for (si, val) in [(0usize, 100u64), (1, 20), (2, 55)] {
            per[si].insert(0usize, (val, 100, 1));
        }
        let lin = vec![
            ("L1".to_string(), vec![0usize, 1]),
            ("L2".to_string(), vec![2usize]),
        ];
        assert_eq!(
            classify(&per, 1, 2.0)[0],
            PhaseAssign::Ambig(AmbigReason::BelowMargin)
        );
        assert_eq!(
            classify_with_lineages(&per, 1, 2.0, &lin)[0],
            PhaseAssign::Owner(0)
        );
    }

    #[test]
    fn classify_with_lineages_enforces_within_lineage_margin() {
        // 系间 {A,B}=155 vs 0 无竞争；系内 A=100/B=55 仍不足 margin → ambig。
        let mut per = vec![FxHashMap::default(); 3];
        for (si, val) in [(0usize, 100u64), (1, 55), (2, 0)] {
            if val > 0 {
                per[si].insert(0usize, (val, 100, 1));
            }
        }
        let lin = vec![
            ("L1".to_string(), vec![0usize, 1]),
            ("L2".to_string(), vec![2usize]),
        ];
        assert_eq!(
            classify_with_lineages(&per, 1, 2.0, &lin)[0],
            PhaseAssign::Ambig(AmbigReason::BelowMargin)
        );
    }

    #[test]
    fn classify_with_lineages_never_demotes_old_owner() {
        // 旧逐画布 owner A (100 vs 第二 40 = 2.5 ≥2)；系汇总 {A,B}=110 vs {C,D}=80
        // 不足 2×，但复活规则只救不降 → 仍 Owner A。
        let mut per = vec![FxHashMap::default(); 4];
        for (si, val) in [(0usize, 100u64), (1, 10), (2, 40), (3, 40)] {
            per[si].insert(0usize, (val, 100, 1));
        }
        let lin = vec![
            ("L1".to_string(), vec![0usize, 1]),
            ("L2".to_string(), vec![2usize, 3]),
        ];
        assert_eq!(classify(&per, 1, 2.0)[0], PhaseAssign::Owner(0));
        assert_eq!(
            classify_with_lineages(&per, 1, 2.0, &lin)[0],
            PhaseAssign::Owner(0)
        );
    }

    #[test]
    fn classify_with_lineages_keeps_base_ambig_reason_when_rescue_fails() {
        // contig0: 旧判 BelowMargin（C100 vs A60）；系汇总 {A,B}=100 vs {C}=100 打平
        // → 复活失败，保留旧原因/旧分类。
        // contig1: 旧判 Tie（A=B=100）；系内画布 A/B 仍打平 → 复活失败，保留 Tie。
        let mut per = vec![FxHashMap::default(); 3];
        for (si, val) in [(0usize, 60u64), (1, 40), (2, 100)] {
            per[si].insert(0usize, (val, 100, 1));
        }
        for slot in per.iter_mut().take(2) {
            slot.insert(1usize, (100, 100, 1));
        }
        let lin = vec![("L1".to_string(), vec![0usize, 1])];
        let a = classify_with_lineages(&per, 2, 2.0, &lin);
        assert_eq!(a[0], PhaseAssign::Ambig(AmbigReason::BelowMargin));
        assert_eq!(a[1], PhaseAssign::Ambig(AmbigReason::Tie));
    }

    #[test]
    fn classify_single_canvas_owner() {
        let per = vec![m(&[(3, (50, 9000, 2)), (7, (10, 500, 1))]), m(&[])];
        let a = classify(&per, 10, 2.0);
        assert_eq!(a[3], PhaseAssign::Owner(0));
        assert_eq!(a[7], PhaseAssign::Owner(0));
        assert_eq!(a[0], PhaseAssign::Unplaced);
    }

    #[test]
    fn classify_margin_boundary() {
        // 恰好 2×：归胜者（严格小于才二义）；1.95×：BelowMargin。
        let per = vec![m(&[(1, (40, 100, 1)), (2, (39, 100, 1))]), m(&[(1, (20, 50, 1)), (2, (20, 50, 1))])];
        let a = classify(&per, 3, 2.0);
        assert_eq!(a[1], PhaseAssign::Owner(0));
        assert_eq!(a[2], PhaseAssign::Ambig(AmbigReason::BelowMargin));
    }

    #[test]
    fn classify_below_margin() {
        // 29 vs 15：比值 1.93 < 2 → 二义（恰好 2× 归胜者，见 boundary 用例）。
        let per = vec![m(&[(0, (29, 100, 1))]), m(&[(0, (15, 60, 1))])];
        let a = classify(&per, 1, 2.0);
        assert_eq!(a[0], PhaseAssign::Ambig(AmbigReason::BelowMargin));
    }

    #[test]
    fn classify_three_way_winner_first_species_on_tie() {
        // tie 必 ambig（并列时 best_two 的物种序仅用于确定性选择，不落 Owner）。
        let per = vec![m(&[(5, (9, 9, 1))]), m(&[(5, (9, 9, 1))]), m(&[(5, (4, 4, 1))])];
        let a = classify(&per, 6, 1.5);
        assert_eq!(a[5], PhaseAssign::Ambig(AmbigReason::Tie));
    }

    #[test]
    fn classify_margin_one_accepts_any_margin() {
        let per = vec![m(&[(0, (5, 5, 1))]), m(&[(0, (4, 4, 1))])];
        let a = classify(&per, 1, 1.0);
        assert_eq!(a[0], PhaseAssign::Owner(0));
    }

    #[test]
    fn count_partitions_all_contigs() {
        // c0 独摆→Owner0；c1 独摆→Owner1；c2 9vs5（<2×）→二义；c3 零证据→Unplaced。
        let per = vec![m(&[(0, (9, 9, 1)), (2, (9, 9, 1))]), m(&[(1, (9, 9, 1)), (2, (5, 5, 1))])];
        let a = classify(&per, 4, 2.0);
        let c = count(&a);
        assert_eq!((c.owner, c.ambig_tie, c.ambig_margin, c.unplaced), (2, 0, 1, 1));
        assert_eq!(a[0], PhaseAssign::Owner(0));
        assert_eq!(a[1], PhaseAssign::Owner(1));
        assert_eq!(a[2], PhaseAssign::Ambig(AmbigReason::BelowMargin));
        assert_eq!(a[3], PhaseAssign::Unplaced);
    }

    #[test]
    fn sp_hit_thresholds() {
        // span=1000：37 bp bleed 不算命中；100 bp（恰 10%）算；span=0 防御性放行。
        assert!(!sp_hit(37, 1000));
        assert!(sp_hit(100, 1000));
        assert!(sp_hit(2000, 1000)); // 摆放跨多窗口可超 span
        assert!(sp_hit(0, 0));
    }

    #[test]
    fn lineage_verdict_forms() {
        let lin = vec![("P".to_string(), vec![0usize, 1]), ("W".to_string(), vec![2, 3])];
        assert_eq!(lineage_verdict(&[true, false, false, true], &lin), (true, "P1of2|W1of2".into()));
        assert_eq!(lineage_verdict(&[true, true, false, true], &lin), (false, "P2of2|W1of2".into()));
        assert_eq!(lineage_verdict(&[false, false, true, true], &lin), (false, "P0of2|W2of2".into()));
        assert_eq!(lineage_verdict(&[true, true, true, true], &[]), (true, "".into()));
    }

    #[test]
    fn score_placements_sums_across_regions() {
        // 聚合语义：同一 contig 跨 region 求和（手工拼最小 TargetResult）。
        use crate::target::{PlacementSource, TargetPlacement, TargetRegion};
        let mk = |contig: usize, anchors: usize, len: usize| TargetPlacement { qstart: 0,
            contig,
            start: 0,
            len,
            flip: false,
            anchors,
            source: PlacementSource::Dna,
        };
        let mut agg: FxHashMap<usize, ContigScore> = FxHashMap::default();
        for r in [
            vec![mk(4, 30, 4000), mk(9, 5, 200)],
            vec![mk(4, 10, 1500)],
        ] {
            let tr = TargetRegion {
                def: crate::target::RegionDef {
                    seqid_idx: 0,
                    start: 0,
                    end: 1,
                    genes: vec![crate::target::Gene {
                        seqid: "chr1".into(),
                        start: 0,
                        end: 1,
                        name: "g".into(),
                        strand: '+',
                    }],
                },
                seq: Vec::new(),
                depth_sum: 0,
                covered: 0,
                placements: r,
            };
            let res = TargetResult {
                regions: vec![tr],
                stats: Default::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            };
            let one = score_placements(&res);
            for (k, v) in one {
                let e = agg.entry(k).or_insert((0, 0, 0));
                e.0 += v.0;
                e.1 += v.1;
                e.2 += v.2;
            }
        }
        assert_eq!(agg[&4], (40, 5500, 2));
        assert_eq!(agg[&9], (5, 200, 1));
    }

    #[test]
    fn score_placements_excludes_spliced_sources() {
        use crate::target::{PlacementSource, TargetPlacement, TargetRegion};
        let mk = |source| TargetPlacement {
            qstart: 0,
            contig: 1,
            start: 0,
            len: 100,
            flip: false,
            anchors: 100,
            source,
        };
        let tr = TargetRegion {
            def: crate::target::RegionDef {
                seqid_idx: 0,
                start: 0,
                end: 1000,
                genes: vec![],
            },
            seq: Vec::new(),
            depth_sum: 0,
            covered: 0,
            placements: vec![mk(PlacementSource::Dna), mk(PlacementSource::Spliced)],
        };
        let res = TargetResult {
            regions: vec![tr],
            stats: Default::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let m = score_placements(&res);
        assert_eq!(m.get(&1).map(|s| s.0), Some(100));
        assert_eq!(m.get(&1).map(|s| s.2), Some(1));
    }
}

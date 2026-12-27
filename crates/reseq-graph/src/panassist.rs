//! `--pan-graph-assist`：pan 辅助解图·延迟裁决。
//!
//! Phase A 的 cleanup 败者（tip / bubble）不再当场丢弃，而是连同判因入坟场
//! 账本（[`crate::cleanup::Graveyard`]）；Phase B 结束后本模块提供：
//!
//! - [`readmit_verdict`]：每条坟场条目的静态裁决（`RejectShort` / `Candidate`）。
//! - [`problem_regions`]：画布上"pan 期望存在、但 manifest 覆盖不足"的位点
//!   （`missing` / `partial`，与 `target::write_gene_manifest` 同口径）。
//! - [`GraveRow`] / [`graveyard_tsv`]：全量裁决表 `out.pan_graveyard.tsv`。
//! - [`AssistSummary`] / [`summary_json_block`]：banner / summary JSON 记账。
//!
//! 执行层（锚定 + 只填 N 回写）在 `target::panassist_merge`。首版与
//! `--pan-prune` 互斥，故不存在 `unevaluated` 位点输入。

use std::io::Write;
use std::path::Path;

use crate::cleanup::GraveEntry;
use crate::panloci::PanLocus;

/// 延迟裁决参数（`--pan-graph-assist-min-len`）。
#[derive(Debug, Clone, Copy)]
pub struct AssistParams {
    pub min_len: usize,
}

/// 坟场条目的静态裁决。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// 长度 < min_len：不参与锚定。
    RejectShort,
    /// 可参与问题位点锚定（是否真复活由画布锚定决定）。
    Candidate,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::RejectShort => "reject_short",
            Verdict::Candidate => "candidate",
        }
    }
}

/// 每个坟场条目的静态裁决（与画布无关）：len ≥ min_len → Candidate。
pub fn readmit_verdict(entries: &[GraveEntry], p: &AssistParams) -> Vec<Verdict> {
    entries
        .iter()
        .map(|e| {
            if e.unitig.seq.len() < p.min_len {
                Verdict::RejectShort
            } else {
                Verdict::Candidate
            }
        })
        .collect()
}

/// 一个基因的 manifest 覆盖状态输入：(基因名, covered_bp, gene_len)。
pub type GeneCover = (String, u64, u64);

/// 与 `target::write_gene_manifest` 同口径的 status：
/// covered==0 → missing；covered/len ≥ 0.9 → full；否则 partial。
pub fn manifest_status(covered: u64, len: u64) -> &'static str {
    if covered == 0 {
        "missing"
    } else if covered as f64 / len.max(1) as f64 >= 0.9 {
        "full"
    } else {
        "partial"
    }
}

/// 一个问题位点：本画布上 pan 期望存在、但 manifest 覆盖不足（missing /
/// partial）的 region。region 内每个触发基因都属于某个 pan locus 的**本画布
/// 成员**；`scope` 记录 pan 证据强度：
/// - `cross_canvas`：至少一个命中 locus 在 ≥2 个声明画布有成员（保守位点）；
/// - `canvas_member`：命中 locus 仅本画布有成员（本画布注释基因，仍属期望）。
#[derive(Debug, Clone, PartialEq)]
pub struct ProblemRegion {
    pub region: usize,
    /// 命中的 pan locus id（`PanLocus.id`，升序去重；对应 loci.tsv 的 `L{id}`）
    pub loci: Vec<usize>,
    /// 触发问题（missing/partial 且属于上述 locus）的基因名（字典序去重）
    pub genes: Vec<String>,
    pub scope: &'static str,
}

/// 纯函数：计算本画布（`species`）的问题 region 列表（按 region idx 升序）。
/// `regions[i]` = region i 的逐基因 (name, covered_bp, gene_len)（与 manifest
/// 写时口径一致）。
pub fn problem_regions(
    loci: &[PanLocus],
    names: &[String],
    species: &str,
    regions: &[Vec<GeneCover>],
) -> Vec<ProblemRegion> {
    use std::collections::{BTreeMap, BTreeSet};
    let declared: BTreeSet<&str> = names.iter().map(|s| s.as_str()).collect();
    // 每个 locus 的跨画布成员物种数（只数声明画布；键 = PanLocus.id）
    let mut span: BTreeMap<usize, usize> = BTreeMap::new();
    for l in loci {
        let sps: BTreeSet<&str> = l
            .members
            .iter()
            .filter(|m| declared.contains(m.species.as_str()))
            .map(|m| m.species.as_str())
            .collect();
        span.insert(l.id, sps.len());
    }
    // (本画布物种, 基因) → locus id
    let mut by_gene: BTreeMap<(&str, &str), Vec<usize>> = BTreeMap::new();
    for l in loci {
        for m in &l.members {
            if m.species == species {
                let v = by_gene
                    .entry((m.species.as_str(), m.gene.as_str()))
                    .or_default();
                if !v.contains(&l.id) {
                    v.push(l.id);
                }
            }
        }
    }
    let mut out = Vec::new();
    for (ri, genes) in regions.iter().enumerate() {
        let mut hit_loci: BTreeSet<usize> = BTreeSet::new();
        let mut hit_genes: BTreeSet<String> = BTreeSet::new();
        for (name, covered, len) in genes {
            if manifest_status(*covered, *len) == "full" {
                continue;
            }
            if let Some(ls) = by_gene.get(&(species, name.as_str())) {
                for &li in ls {
                    hit_loci.insert(li);
                    hit_genes.insert(name.clone());
                }
            }
        }
        if hit_loci.is_empty() {
            continue;
        }
        let scope = if hit_loci
            .iter()
            .any(|lid| span.get(lid).copied().unwrap_or(0) >= 2)
        {
            "cross_canvas"
        } else {
            "canvas_member"
        };
        out.push(ProblemRegion {
            region: ri,
            loci: hit_loci.into_iter().collect(),
            genes: hit_genes.into_iter().collect(),
            scope,
        });
    }
    out
}

/// `out.pan_graveyard.tsv` 的一行。
#[derive(Debug, Clone)]
pub struct GraveRow {
    pub ledger_idx: usize,
    pub reason: &'static str,
    pub len: usize,
    pub cov_mean: f64,
    /// 画布物种名；"-" = 未在任何画布复活（reject_short / candidate）
    pub species: String,
    /// 0-based region 下标；None = "-"
    pub region: Option<usize>,
    /// "L{id}"（多个逗号连接）或 "-"
    pub locus: String,
    /// readmitted | candidate | reject_short
    pub verdict: &'static str,
    pub basis: String,
}

/// 全量裁决表文本（`#pan-graveyard v1` + 表头 + 行）。
pub fn graveyard_tsv(rows: &[GraveRow]) -> String {
    let mut s = String::new();
    s.push_str("#pan-graveyard v1\n");
    s.push_str("ledger_idx\treason\tlen\tcov_mean\tspecies\tregion\tlocus\tverdict\tbasis\n");
    for r in rows {
        let region = match r.region {
            Some(ri) => (ri + 1).to_string(),
            None => "-".to_string(),
        };
        s.push_str(&format!(
            "{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\n",
            r.ledger_idx,
            r.reason,
            r.len,
            r.cov_mean,
            r.species,
            region,
            r.locus,
            r.verdict,
            r.basis
        ));
    }
    s
}

/// 写 `out.pan_graveyard.tsv`。
pub fn write_graveyard_tsv(path: &Path, rows: &[GraveRow]) -> std::io::Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    w.write_all(graveyard_tsv(rows).as_bytes())?;
    w.flush()
}

/// 单画布延迟裁决记账。
#[derive(Debug, Clone, Default)]
pub struct SpeciesAssist {
    pub species: String,
    pub problem_regions: usize,
    /// place_contig 锚定命中数（≥min_anchors 且 2× 支配）
    pub anchored: usize,
    /// 通过"真实改善非 full 基因"校验并回写的复活数
    pub readmitted: usize,
    pub painted_bp: u64,
}

/// 全局延迟裁决记账（banner / summary JSON）。
#[derive(Debug, Clone, Default)]
pub struct AssistSummary {
    pub graveyard: usize,
    pub rejects_short: usize,
    pub candidates: usize,
    pub anchored: usize,
    pub readmitted: usize,
    pub painted_bp: u64,
    pub per_species: Vec<SpeciesAssist>,
}

impl AssistSummary {
    pub fn totals(&self) -> String {
        format!(
            "坟场条目={} 短拒={} 候选={} 锚定命中={} 复活={} 填 N={} bp",
            self.graveyard,
            self.rejects_short,
            self.candidates,
            self.anchored,
            self.readmitted,
            self.painted_bp
        )
    }
}

/// 每个画布的 banner 摘要行。
pub fn species_banner(s: &SpeciesAssist) -> String {
    format!(
        "[{}] 问题位点={} 锚定命中={} 复活={} 填 N={} bp",
        s.species, s.problem_regions, s.anchored, s.readmitted, s.painted_bp
    )
}

/// summary JSON 的条件块（`--pan-graph-assist` 关闭时调用方不注入 → 零痕迹）。
pub fn summary_json_block(s: &AssistSummary) -> String {
    let mut ps = String::from("[");
    for (i, sp) in s.per_species.iter().enumerate() {
        if i > 0 {
            ps.push_str(", ");
        }
        ps.push_str(&format!(
            "{{\"species\": \"{}\", \"problem_regions\": {}, \"anchored\": {}, \"readmitted\": {}, \"painted_bp\": {}}}",
            sp.species, sp.problem_regions, sp.anchored, sp.readmitted, sp.painted_bp
        ));
    }
    ps.push(']');
    format!(
        ",\n  \"pan_graph_assist\": {{\"graveyard\": {}, \"rejects_short\": {}, \"candidates\": {}, \"anchored\": {}, \"readmitted\": {}, \"painted_bp\": {}, \"per_species\": {}}}\n",
        s.graveyard, s.rejects_short, s.candidates, s.anchored, s.readmitted, s.painted_bp, ps
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cleanup::{GraveEntry, GraveReason};
    use crate::panloci::{LocusMember, LocusSrc, PanLocus};
    use crate::types::Unitig;

    fn u(seq: &[u8], cov: f64) -> Unitig {
        Unitig {
            seq: seq.to_vec(),
            cov_min: cov as u16,
            cov_mean: cov,
            cov_max: cov as u16,
            n_kmers: 1,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    fn entry(seq: &[u8], idx: usize) -> GraveEntry {
        GraveEntry {
            unitig: u(seq, 2.0),
            input_idx: idx,
            reason: GraveReason::TipLeft,
        }
    }

    fn lm(sp: &str, g: &str) -> LocusMember {
        LocusMember {
            species: sp.into(),
            gene: g.into(),
            seqid: "c".into(),
            lo: 0,
            hi: 100,
            src: LocusSrc::Orth,
        }
    }

    #[test]
    fn readmit_verdict_length_gate() {
        let es = vec![
            entry(b"ACGT", 0),
            entry(&[b'A'; 60], 1),
            entry(&[b'C'; 59], 2),
            entry(&[b'G'; 61], 3),
        ];
        let v = readmit_verdict(&es, &AssistParams { min_len: 60 });
        assert_eq!(
            v,
            vec![
                Verdict::RejectShort,
                Verdict::Candidate,
                Verdict::RejectShort,
                Verdict::Candidate
            ]
        );
        assert_eq!(v[0].as_str(), "reject_short");
        assert_eq!(v[1].as_str(), "candidate");
    }

    #[test]
    fn manifest_status_boundaries() {
        assert_eq!(manifest_status(0, 100), "missing");
        assert_eq!(manifest_status(89, 100), "partial");
        assert_eq!(manifest_status(90, 100), "full");
        assert_eq!(manifest_status(0, 0), "missing");
    }

    #[test]
    fn problem_regions_rule_table() {
        let names: Vec<String> = ["A", "B", "C"].iter().map(|s| s.to_string()).collect();
        // 故意让 PanLocus.id ≠ 向量下标（id 是 loci.tsv 的 locus 号，L{id} 可溯源）
        let loci = vec![
            // id 5：A/B 保守（跨 2 画布）
            PanLocus {
                id: 5,
                members: vec![lm("A", "gA0"), lm("B", "gB0")],
            },
            // id 8：仅 A 的画布成员（canvas_member）
            PanLocus {
                id: 8,
                members: vec![lm("A", "gA1")],
            },
            // id 11：B/C 保守
            PanLocus {
                id: 11,
                members: vec![lm("B", "gB2"), lm("C", "gC2")],
            },
            // id 14：A/B 保守（另一个 locus）
            PanLocus {
                id: 14,
                members: vec![lm("A", "gA2"), lm("B", "gB2x")],
            },
        ];
        // 画布 A 的 region 状态：
        let regions: Vec<Vec<GeneCover>> = vec![
            // r0：L5 的 gA0 missing、另一个满覆盖基因 → problem cross_canvas
            vec![("gA0".to_string(), 0, 100), ("other".to_string(), 100, 100)],
            // r1：L5 partial（85/100）→ problem cross_canvas
            vec![("gA0".to_string(), 85, 100)],
            // r2：L8 missing → problem canvas_member
            vec![("gA1".to_string(), 0, 200)],
            // r3：L5 full（90/100）→ 不是 problem
            vec![("gA0".to_string(), 90, 100)],
            // r4：基因不在任何 locus → 不是 problem
            vec![("nope".to_string(), 0, 100)],
            // r5：L11 的成员是 B/C 的基因名，A 画布同名不算（只认本画布物种成员）
            vec![("gB2".to_string(), 0, 100)],
            // r6：同一 region 混两个 locus 的 partial 基因 → loci 升序、genes 字典序
            vec![("gA1".to_string(), 10, 100), ("gA0".to_string(), 10, 100)],
            // r7：仅 genomic-member-locus（id 8）与缺失的保守 locus（id 14）同 region
            vec![("gA1".to_string(), 10, 100), ("gA2".to_string(), 0, 100)],
        ];
        let pr = problem_regions(&loci, &names, "A", &regions);
        let desc: Vec<(usize, Vec<usize>, Vec<String>, &str)> = pr
            .iter()
            .map(|p| (p.region, p.loci.clone(), p.genes.clone(), p.scope))
            .collect();
        assert_eq!(
            desc,
            vec![
                (0, vec![5], vec!["gA0".to_string()], "cross_canvas"),
                (1, vec![5], vec!["gA0".to_string()], "cross_canvas"),
                (2, vec![8], vec!["gA1".to_string()], "canvas_member"),
                (
                    6,
                    vec![5, 8],
                    vec!["gA0".to_string(), "gA1".to_string()],
                    "cross_canvas"
                ),
                (
                    7,
                    vec![8, 14],
                    vec!["gA1".to_string(), "gA2".to_string()],
                    "cross_canvas"
                ),
            ]
        );
        // 无问题位点 / 空输入 → 空
        let all_full: Vec<Vec<GeneCover>> = vec![vec![("gA0".to_string(), 100, 100)]];
        assert!(problem_regions(&loci, &names, "A", &all_full).is_empty());
        assert!(problem_regions(&loci, &names, "A", &[]).is_empty());
    }

    #[test]
    fn graveyard_tsv_format_and_summary_block() {
        let rows = vec![
            GraveRow {
                ledger_idx: 0,
                reason: "tip_left",
                len: 40,
                cov_mean: 3.0,
                species: "-".into(),
                region: None,
                locus: "-".into(),
                verdict: "reject_short",
                basis: "len<60".into(),
            },
            GraveRow {
                ledger_idx: 1,
                reason: "bubble_lost",
                len: 200,
                cov_mean: 2.5,
                species: "A".into(),
                region: Some(3),
                locus: "L0".into(),
                verdict: "readmitted",
                basis: "cross_canvas:missing".into(),
            },
            GraveRow {
                ledger_idx: 2,
                reason: "tip_right",
                len: 70,
                cov_mean: 1.0,
                species: "-".into(),
                region: None,
                locus: "-".into(),
                verdict: "candidate",
                basis: "no_anchor".into(),
            },
        ];
        let t = graveyard_tsv(&rows);
        let lines: Vec<&str> = t.lines().collect();
        assert_eq!(lines[0], "#pan-graveyard v1");
        assert_eq!(
            lines[1],
            "ledger_idx\treason\tlen\tcov_mean\tspecies\tregion\tlocus\tverdict\tbasis"
        );
        assert_eq!(
            lines[2],
            "0\ttip_left\t40\t3.00\t-\t-\t-\treject_short\tlen<60"
        );
        assert_eq!(
            lines[3],
            "1\tbubble_lost\t200\t2.50\tA\t4\tL0\treadmitted\tcross_canvas:missing"
        );
        assert_eq!(
            lines[4],
            "2\ttip_right\t70\t1.00\t-\t-\t-\tcandidate\tno_anchor"
        );

        let s = AssistSummary {
            graveyard: 3,
            rejects_short: 1,
            candidates: 2,
            anchored: 1,
            readmitted: 1,
            painted_bp: 88,
            per_species: vec![SpeciesAssist {
                species: "A".into(),
                problem_regions: 2,
                anchored: 1,
                readmitted: 1,
                painted_bp: 88,
            }],
        };
        let blk = summary_json_block(&s);
        assert!(blk.starts_with(",\n  \"pan_graph_assist\": {"));
        assert!(blk.contains("\"graveyard\": 3"));
        assert!(blk.contains("\"per_species\": [{\"species\": \"A\", \"problem_regions\": 2, \"anchored\": 1, \"readmitted\": 1, \"painted_bp\": 88}]"));
        assert!(blk.ends_with("\n"));
        assert!(s.totals().contains("坟场条目=3"));
        assert!(species_banner(&s.per_species[0]).contains("复活=1"));
    }
}

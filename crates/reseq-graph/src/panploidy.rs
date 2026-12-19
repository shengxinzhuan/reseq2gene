//! pan 模式跨画布联合多倍体召回（`--ploidy-pan`，opt-in）。
//!
//! 现有 pan `--ploidy` 把每张参考画布当独立坐标锚、各跑一遍四律；画布之间
//! 互斥/冗余/亚基因组关系都没有利用。本模块把多画布证据合到 **pan-locus**
//! 粒度：每条 contig 先按跨画布摆放 anchors 归属到唯一 owner 画布（并列取
//! 输入序在前者，保证冗余画布不重复计数）；各画布只保留自己 owner 的证据，
//! 用跨画布汇总的 λ̂ 抽取等位簇（同源池作为该画布参考样簇一并返回）；同一
//! pan-locus 下的所有画布簇合并后统一执行剂量/四律裁决，等位带画布+基因标签。
//!
//! 边界：只接受“每张画布在该 pan-locus 至多 1 个成员”的位点（多成员拷贝
//! 家族语义不同，跳过并在横幅报告数）；每张画布默认用主 placements，不使用
//! local-assembly 额外证据以免跨画布双计。

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use reseq_common::error::CommonError;
use rustc_hash::FxHashMap;

use crate::panloci::PanLocus;
use crate::phase::ContigScore;
use crate::ploidy::{LocusRecall, PloidyParams, Verdict};

/// 单条等位簇（来自某个画布成员基因）。
#[derive(Debug, Clone)]
pub struct PanAllele {
    pub canvas: String,
    pub gene: String,
    pub allele: String,
    pub dosage: f64,
    pub consensus: Option<Vec<u8>>,
    pub fragmented: bool,
}

/// 一个 pan-locus 的联合多倍体召回结果。
#[derive(Debug, Clone)]
pub struct PanCall {
    pub locus_id: usize,
    pub n_species: usize,
    pub n_members: usize,
    pub verdict: Verdict,
    pub dosage_total: f64,
    pub n_alleles: usize,
    pub fragmented: bool,
    pub members: Vec<String>,
    pub parts: Vec<PanAllele>,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct PanBuildStats {
    pub eligible: usize,
    pub multi_member: usize,
    pub with_parts: usize,
}

/// 每张画布在该 pan-locus 至多 1 个成员才参与联合裁决。
fn eligible(locus: &PanLocus, names: &[String]) -> bool {
    names
        .iter()
        .all(|sp| locus.members.iter().filter(|m| m.species == *sp).count() <= 1)
}

/// 跨画布汇总 λ̂：每个 eligible pan-locus 把各画布成员基因的原始列均深相加
/// （每份拷贝被 owner 归到唯一画布，和 ≈ 总拷贝数 × 单拷贝深度），取非零
/// 位点的 q75 ÷ P（与单画布公式一致）；非零位点不足 2 时退回 coverage_peak/2。
pub fn estimate_pan_lambda(
    loci: &[PanLocus],
    names: &[String],
    depth_maps: &[HashMap<String, f64>],
    ploidy: usize,
    coverage_peak_fallback: f64,
) -> (f64, usize) {
    let mut vals: Vec<f64> = Vec::new();
    for l in loci {
        if !eligible(l, names) {
            continue;
        }
        let mut sum = 0.0f64;
        for m in &l.members {
            let Some(si) = names.iter().position(|n| *n == m.species) else {
                continue;
            };
            if let Some(&d) = depth_maps[si].get(&m.gene) {
                sum += d.max(0.0);
            }
        }
        if sum > 0.0 {
            vals.push(sum);
        }
    }
    let nz = vals.len();
    if vals.len() >= 2 {
        vals.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
        let q75 = vals[(vals.len() as f64 * 0.75).ceil() as usize - 1];
        (q75 / ploidy as f64, nz)
    } else if coverage_peak_fallback > 0.0 {
        (coverage_peak_fallback / 2.0, nz)
    } else {
        (1.0, nz)
    }
}

/// 合并各画布已抽取的基因等位簇，按 pan-locus 统一执行剂量门 + 铁律。
/// `recalls[si]` 为画布 si 的 `gene -> LocusRecall`（其 parts 已按 pan λ 标定、
/// 含由同源池生成的参考样簇）。
pub fn build_pan_calls(
    loci: &[PanLocus],
    names: &[String],
    recalls: &[HashMap<String, LocusRecall>],
    p: &PloidyParams,
    depth_maps: &[HashMap<String, f64>],
    lam_cov: f64,
) -> (Vec<PanCall>, PanBuildStats) {
    let mut calls: Vec<PanCall> = Vec::new();
    let mut stats = PanBuildStats::default();
    let mut order: Vec<&PanLocus> = loci.iter().collect();
    order.sort_by_key(|l| l.id);
    for l in order {
        if !eligible(l, names) {
            stats.multi_member += 1;
            continue;
        }
        stats.eligible += 1;
        let mut members: Vec<String> = l
            .members
            .iter()
            .map(|m| format!("{}:{}", m.species, m.gene))
            .collect();
        members.sort();
        let mut parts: Vec<PanAllele> = Vec::new();
        for m in &l.members {
            let Some(si) = names.iter().position(|n| *n == m.species) else {
                continue;
            };
            let Some(rec) = recalls[si].get(&m.gene) else {
                continue;
            };
            // 该画布成员基因的证据原始列均深 → 观测到的拷贝剂量上限。碎片化
            // 证据的多个等位簇各自按覆盖块均深计剂量时会重复累加（各块都按
            // 整份拷贝算），先按此上限等比压低总剂量再过滤 min_dosage。
            let expected = depth_maps
                .get(si)
                .and_then(|dm| dm.get(&m.gene))
                .copied()
                .unwrap_or(0.0)
                / lam_cov.max(1e-9);
            let start = parts.len();
            for pt in &rec.parts {
                if !pt.dosage.is_finite() || pt.dosage <= 0.0 {
                    continue;
                }
                parts.push(PanAllele {
                    canvas: m.species.clone(),
                    gene: m.gene.clone(),
                    allele: String::new(),
                    dosage: pt.dosage,
                    consensus: pt.consensus.clone(),
                    fragmented: pt.fragmented,
                });
            }
            let sum_parts: f64 = parts[start..].iter().map(|x| x.dosage).sum();
            if expected > 1e-9 && sum_parts > expected {
                let scale = expected / sum_parts;
                for x in &mut parts[start..] {
                    x.dosage *= scale;
                }
            }
        }
        parts.retain(|x| x.dosage + 1e-9 >= p.min_dosage);
        parts.sort_by(|a, b| {
            b.dosage
                .partial_cmp(&a.dosage)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.canvas.cmp(&b.canvas))
                .then_with(|| a.gene.cmp(&b.gene))
                .then_with(|| {
                    a.consensus
                        .as_deref()
                        .unwrap_or(&[])
                        .cmp(b.consensus.as_deref().unwrap_or(&[]))
                })
        });
        for (i, part) in parts.iter_mut().enumerate() {
            part.allele = format!("A{}", i + 1);
        }
        let mut total: f64 = parts.iter().map(|x| x.dosage).sum();
        if total == 0.0 {
            total = 0.0;
        }
        let big_p = p.ploidy as f64;
        let mut verdict = if total < 0.25 * big_p {
            Verdict::Absence
        } else if total > big_p + 0.5 || parts.len() > p.ploidy {
            Verdict::Ambig
        } else {
            let sum_round: f64 = parts.iter().map(|x| x.dosage.round()).sum();
            if (sum_round - total.round()).abs() >= 2.0 {
                Verdict::Ambig
            } else if parts.len() >= 2 {
                Verdict::Recalled
            } else {
                match parts.first() {
                    Some(pt) if pt.dosage > 1.5 => Verdict::Collapsed,
                    Some(_) => Verdict::Single,
                    None => Verdict::Absence,
                }
            }
        };
        if matches!(
            verdict,
            Verdict::Recalled | Verdict::Collapsed | Verdict::Single
        ) && total < 0.6 * big_p
        {
            verdict = Verdict::LowDepth;
        }
        if matches!(verdict, Verdict::Absence | Verdict::Ambig) {
            parts.clear();
        }
        if !parts.is_empty() {
            stats.with_parts += 1;
        }
        let fragmented = parts.iter().any(|x| x.fragmented);
        let n_alleles = parts.len();
        calls.push(PanCall {
            locus_id: l.id,
            n_species: {
                let mut sps: Vec<&str> = l.members.iter().map(|m| m.species.as_str()).collect();
                sps.sort_unstable();
                sps.dedup();
                sps.len()
            },
            n_members: l.members.len(),
            verdict,
            dosage_total: total,
            n_alleles,
            fragmented,
            members,
            parts,
        });
    }
    (calls, stats)
}

/// 写 `out.pan_ploidy.tsv`（契约 `#pan-ploidy v1`）。只含 eligible pan-locus。
pub fn write_pan_ploidy_tsv(
    path: &Path,
    calls: &[PanCall],
    ploidy: usize,
    min_dosage: f64,
    stats: &PanBuildStats,
) -> Result<(), CommonError> {
    let f = crate::phase::create_with_parent(path)?;
    let mut w = std::io::BufWriter::new(f);
    writeln!(w, "#pan-ploidy v1")?;
    writeln!(
        w,
        "#params\tploidy={ploidy}\tmin_dosage={min_dosage:.2}\teligible_loci={}\tmulti_member_skipped={}",
        stats.eligible, stats.multi_member
    )?;
    writeln!(
        w,
        "#columns\tlocus_id\tn_species\tn_members\tploidy\tverdict\tn_alleles\tdosage_total\tfragmented\tmembers\talleles"
    )?;
    for c in calls {
        let alleles = if c.parts.is_empty() {
            "-".to_string()
        } else {
            c.parts
                .iter()
                .map(|x| format!("{}:{}:{}:d{:.2}", x.canvas, x.gene, x.allele, x.dosage))
                .collect::<Vec<_>>()
                .join(";")
        };
        writeln!(
            w,
            "L{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}",
            c.locus_id,
            c.n_species,
            c.n_members,
            ploidy,
            c.verdict.as_str(),
            c.n_alleles,
            c.dosage_total,
            u8::from(c.fragmented),
            c.members.join(","),
            alleles
        )?;
    }
    w.flush()?;
    Ok(())
}

/// 写 `out.pan_ploidy_alleles.fa`：`recalled` pan-locus 的全部等位簇共识。
pub fn write_pan_ploidy_alleles_fa(path: &Path, calls: &[PanCall]) -> Result<usize, CommonError> {
    let f = crate::phase::create_with_parent(path)?;
    let mut w = std::io::BufWriter::new(f);
    let mut n = 0usize;
    for c in calls {
        if c.verdict != Verdict::Recalled {
            continue;
        }
        for pt in &c.parts {
            let Some(cs) = pt.consensus.as_deref() else {
                continue;
            };
            writeln!(
                w,
                ">pan_L{}_{}_{}_{} locus=L{} canvas={} gene={} allele={} dosage={:.2} n_alleles={}",
                c.locus_id,
                pt.canvas,
                pt.gene,
                pt.allele,
                c.locus_id,
                pt.canvas,
                pt.gene,
                pt.allele,
                pt.dosage,
                c.n_alleles
            )?;
            for chunk in cs.chunks(60) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
            n += 1;
        }
    }
    w.flush()?;
    Ok(n)
}

/// 从跨画布 anchor 分数表算每条 contig 的 owner 画布（严格最大才归属，
/// 并列=共享保守内容不归属任何画布；无摆放证据 = u32::MAX）。返回
/// `(owners, 各画布计数)`。
pub fn canvas_owners(
    per_sp: &[FxHashMap<usize, ContigScore>],
    n_unitigs: usize,
) -> (Vec<u32>, Vec<u64>) {
    // 全局完全相同的画布（每 contig score 表逐项相同）= 冗余重复画布：只保留
    // 第一张参与 owner 竞争，避免所有 contig 打平后无归属。
    let mut dup_of: Vec<usize> = (0..per_sp.len()).collect();
    for si in 0..per_sp.len() {
        for prev in 0..si {
            if per_sp[si] == per_sp[prev] {
                dup_of[si] = dup_of[prev];
                break;
            }
        }
    }
    let mut counts = vec![0u64; per_sp.len()];
    let owners: Vec<u32> = (0..n_unitigs)
        .map(|ci| {
            let mut best = 0u64;
            let mut best_i = u32::MAX;
            let mut tie = false;
            for (si, m) in per_sp.iter().enumerate() {
                if dup_of[si] != si {
                    continue;
                }
                let a = m.get(&ci).map_or(0, |s| s.0);
                if a > best {
                    best = a;
                    best_i = si as u32;
                    tie = false;
                } else if a == best && a > 0 {
                    tie = true;
                }
            }
            if best_i != u32::MAX && !tie {
                counts[best_i as usize] += 1;
                best_i
            } else {
                u32::MAX
            }
        })
        .collect();
    (owners, counts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::panloci::{LocusMember, LocusSrc};
    use crate::ploidy::AllelePart;

    fn member(sp: &str, gene: &str) -> LocusMember {
        LocusMember {
            species: sp.into(),
            gene: gene.into(),
            seqid: "chr1".into(),
            lo: 0,
            hi: 100,
            src: LocusSrc::Orth,
        }
    }
    fn part(contig: usize, dosage: f64, seq: &[u8]) -> AllelePart {
        AllelePart {
            contigs: vec![contig],
            depth: dosage,
            dosage,
            het_sites: 0,
            fragmented: false,
            consensus: Some(seq.to_vec()),
            diff_ref: 0,
            ref_cmp: 254,
        }
    }
    fn rec(parts: Vec<AllelePart>) -> LocusRecall {
        LocusRecall {
            region: 0,
            verdict: Verdict::Recalled,
            n_alleles: parts.len(),
            dosage_total: parts.iter().map(|p| p.dosage).sum(),
            homol_d: 0.0,
            parts,
            n_direct: 0,
            n_purged: 0,
        }
    }

    #[test]
    fn allopolyploid_sums_subgenome_copies_and_labels_canvases() {
        let names = vec!["A".to_string(), "B".to_string()];
        let loci = vec![PanLocus {
            id: 1,
            members: vec![member("A", "gA"), member("B", "gB")],
        }];
        let mut ra = HashMap::new();
        ra.insert("gA".to_string(), rec(vec![part(0, 2.0, b"AAAA")]));
        let mut rb = HashMap::new();
        rb.insert("gB".to_string(), rec(vec![part(1, 2.0, b"CCCC")]));
        let recalls = vec![ra, rb];
        let (calls, stats) =
            build_pan_calls(&loci, &names, &recalls, &PloidyParams::default(), &[], 1.0);
        assert_eq!(stats.eligible, 1);
        assert_eq!(calls.len(), 1);
        let c = &calls[0];
        assert_eq!(c.verdict, Verdict::Recalled);
        assert_eq!(c.n_alleles, 2);
        assert!((c.dosage_total - 4.0).abs() < 1e-9);
        assert!(c.parts.iter().any(|p| p.canvas == "A" && p.gene == "gA"));
        assert!(c.parts.iter().any(|p| p.canvas == "B" && p.gene == "gB"));
    }

    #[test]
    fn dosage_overcount_is_capped_by_observed_canvas_depth() {
        // 碎片化证据把同一份拷贝拆成多个等位簇时各簇都按整份剂量累加；
        // 合并前按该画布原始列均深/λ 观测到的拷贝剂量封顶，恢复总剂量≈P。
        let names = vec!["A".to_string()];
        let loci = vec![PanLocus {
            id: 3,
            members: vec![member("A", "gA")],
        }];
        let mut ra = HashMap::new();
        ra.insert(
            "gA".to_string(),
            rec(vec![
                part(0, 2.5, b"AAAA"),
                part(1, 2.5, b"AAAT"),
                part(2, 2.5, b"AAAG"),
            ]),
        );
        let recalls = vec![ra];
        let mut dm = HashMap::new();
        dm.insert("gA".to_string(), 4.0);
        let p = PloidyParams {
            ploidy: 4,
            ..PloidyParams::default()
        };
        let (calls, _) = build_pan_calls(&loci, &names, &recalls, &p, &[dm], 1.0);
        assert_eq!(calls.len(), 1);
        let c = &calls[0];
        assert_eq!(c.verdict, Verdict::Recalled);
        assert!((c.dosage_total - 4.0).abs() < 1e-9);
        assert_eq!(c.n_alleles, 3);
    }

    #[test]
    fn multi_member_locus_is_skipped() {
        let names = vec!["A".to_string(), "B".to_string()];
        let loci = vec![PanLocus {
            id: 2,
            members: vec![member("A", "g1"), member("A", "g2"), member("B", "g3")],
        }];
        let empty = vec![HashMap::new(), HashMap::new()];
        let (calls, stats) =
            build_pan_calls(&loci, &names, &empty, &PloidyParams::default(), &[], 1.0);
        assert!(calls.is_empty());
        assert_eq!(stats.multi_member, 1);
        assert_eq!(stats.eligible, 0);
    }

    #[test]
    fn owners_ties_are_shared_and_unplaced_are_max() {
        let mut a = FxHashMap::default();
        let mut b = FxHashMap::default();
        a.insert(0usize, (10u64, 100u64, 1u32));
        b.insert(0usize, (10, 100, 1));
        a.insert(1usize, (5, 50, 1));
        let (owners, counts) = canvas_owners(&[a, b], 3);
        assert_eq!(owners, vec![u32::MAX, 0, u32::MAX]);
        assert_eq!(counts, vec![1, 0]);
        // 完全相同画布 map：冗余合并到首画布
        let mut c = FxHashMap::default();
        c.insert(2usize, (7, 70, 1));
        let d = c.clone();
        let (owners, counts) = canvas_owners(&[c, d], 3);
        assert_eq!(owners[2], 0);
        assert_eq!(counts, vec![1, 0]);
    }
}

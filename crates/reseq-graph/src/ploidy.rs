//! `assembly --ploidy P`：多倍体的位点级等位召回（按倍性召回，绝不谎报）。
//!
//! 场景：用户声明样本倍性 P（三倍体/四倍体/高倍自交系……），希望每个参考
//! 位点按倍性召回多条等位拷贝。与 `--phase`（跨画布互斥归属、系谱连锁）正交：
//! 自多倍体**没有**跨 locus 的系谱信息，任何"P 套全基因组切片"都是随机连锁，
//! 所以本模式的产物是**位点级多等位 + 剂量表**，不假装跨位点相位。
//!
//! 证据 = purge 前的完整摆放集合：幸存摆放（[`TargetRegion::placements`]）∪
//! 被等位清理删除的 alt 快照（[`PurgeResult::purged`]，几何完整），因此
//! `--ploidy` 不改动 purge 本体。分簇判据：DNA 精确锚定、平移对齐、重叠
//! ≥ `min_overlap_bp` 且**零错配** → 同一分簇（union-find）；有错配 → 不同
//! 分簇（错配位点计数入账）；比对不可判（窗口不相交或低复杂度）→ 证据上
//! 无法区分，**合并**并如实记 `fragmented`。
//!
//! 不谎报四律（逐条单测钉死）：
//! 1. **序列相同不可分**：一致拷贝天然是同一分簇，只出 1 条序列 +
//!    `collapsed×m` 剂量标注——覆盖证明"有几份"，证明不了"各自长啥样"；
//! 2. **剂量门槛**：分簇剂量 `d_i = depth_i / c_est` 须 ≥ `min_dosage`
//!    才计独立拷贝（默认 0.6，对齐多数投票 min_majority 的保守语义）；
//! 3. **k ≤ P**：独立簇数超声明倍性即与声明矛盾——6 条清楚的分簇 vs P=4
//!    不会被静默截成 4 条"召回"，而是 `ambig`（深度上界 P+0.5 与铁律 4 的
//!    整数化和必 ≥ 簇数共同把这种矛盾顶出来；截断代码仅作防御带保留）；
//! 4. **整数化自洽**：`Σ round(d_i) − round(D) ≥ 2` 判 `ambig`，只进表
//!    不出序列（分簇剂量互相打架 = 证据不干净，宁缺毋滥）。
//!
//! 剂量标尺自校准：二倍体先验（λ/2）在自多倍体样本上系统性低估拷贝数
//! （直根三倍体的覆盖峰在 3c，按 2D/λ 会得 2≠3），故单拷贝深度
//! `c_est := q75(有证据位点的深度) / P`——上四分位对缺失（PAV 把中位数往
//! 下拉）稳健，上凸污染由铁律 3 的 ambig 上界兜住。位点深度
//! `D = Σ len 加权 cov_mean`（与 `dup_dosage` 同族公式，λ 语义不同已注明）。
//! 深度不足判 `lowdepth`（q<0.6·P）/`absence`（q<0.25·P），缺失不虚构。

use std::io::Write;
use std::path::Path;

use reseq_common::error::CommonError;

use crate::allele::{pair_identity, PurgeResult};
use crate::builder::revcomp_seq;
use crate::target::{PlacementSource, TargetPlacement, TargetRegion};
use crate::types::Unitig;

/// 召回参数（由 CLI 从 `--ploidy` / `--ploidy-min-dosage` 装配）。
#[derive(Debug, Clone, Copy)]
pub struct PloidyParams {
    /// 声明倍性 P（3–16；二倍体即默认管线，不开此门）。
    pub ploidy: usize,
    /// 独立拷贝的最低剂量（铁律 2）。
    pub min_dosage: f64,
    /// 可比对重叠下限（bp），同 purge 的 allele_min_bp 语义。
    pub min_overlap_bp: usize,
    /// 对齐允许的坐标微调（bp），吸收小 indel。
    pub max_shift: i64,
    /// 分簇共识列投票多数阈值（同 target 主共识制式）。
    pub min_majority: f64,
    /// 低复杂度门（8-mer 多样性），同 purge；不过门的比对视为不可判。
    pub min_complexity: f64,
}

impl Default for PloidyParams {
    fn default() -> Self {
        PloidyParams {
            ploidy: 4,
            min_dosage: 0.6,
            min_overlap_bp: 60,
            max_shift: 10,
            min_majority: 0.6,
            min_complexity: 0.5,
        }
    }
}

/// 判定档（`#ploidy v1` 的 verdict 列）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// 召回 ≥2 条有区分证据（跨簇错配位点）的等位。
    Recalled,
    /// 单一分簇但剂量 >1.5：一致拷贝塌缩，如实报份数、不出多份序列。
    Collapsed,
    /// 单拷贝。
    Single,
    /// 位点深度 < 0.6·P·c_est：缺份如实报（PAV/低覆盖不可分）。
    LowDepth,
    /// 位点深度 < 0.25·P·c_est：判缺失，零拷贝。
    Absence,
    /// 铁律 3/4 触发：只进表不出序列。
    Ambig,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::Recalled => "recalled",
            Verdict::Collapsed => "collapsed",
            Verdict::Single => "single",
            Verdict::LowDepth => "lowdepth",
            Verdict::Absence => "absence",
            Verdict::Ambig => "ambig",
        }
    }
}

/// 一个等位分簇（位点窗口内的一条可区分拷贝，或塌缩/碎片合并后的一致拷贝组）。
#[derive(Debug, Clone)]
pub struct AllelePart {
    /// 成员 contig（去重升序）。
    pub contigs: Vec<usize>,
    /// len 加权覆盖深度合计（原始量纲）。
    pub depth: f64,
    /// 剂量 d = depth / c_est（期望为整数份数）。
    pub dosage: f64,
    /// 与其他分簇的错配位点合计（区分证据量）。
    pub het_sites: usize,
    /// 含"不可判→合并"关系（碎片链，连锁未经证据验证）。
    pub fragmented: bool,
    /// 分簇列投票共识；仅 `recalled` 的分簇产出，其余 None。
    pub consensus: Option<Vec<u8>>,
}

/// 一个位点的召回结果。
#[derive(Debug, Clone)]
pub struct LocusRecall {
    pub region: usize,
    pub verdict: Verdict,
    /// 计入召回的等位分簇数（铁律 3 截断后）。
    pub n_alleles: usize,
    /// 位点总剂量 D / c_est（≈拷贝数）。
    pub dosage_total: f64,
    /// 保留分簇（剂量降序，A1 = 最高）。
    pub parts: Vec<AllelePart>,
    pub n_direct: usize,
    pub n_purged: usize,
}

/// 内部证据项：摆放几何 + 来源类。
struct Ev {
    pl: TargetPlacement,
    purged: bool,
}

#[inline]
fn bidx(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 摆放与位点窗的交叠长度（region 局部坐标，防出窗部分计深度）。
fn clip_len(pl: &TargetPlacement, win_len: i64) -> f64 {
    let lo = pl.start.max(0);
    let hi = (pl.start + pl.len as i64).min(win_len);
    (hi - lo).max(0) as f64
}

fn uf_find(uf: &mut [usize], mut x: usize) -> usize {
    while uf[x] != x {
        let p = uf[uf[x]];
        uf[x] = p;
        x = p;
    }
    x
}

fn uf_union(uf: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (uf_find(uf, a), uf_find(uf, b));
    if ra != rb {
        // 树根取小者：与联合顺序无关，保证确定性。
        uf[ra.max(rb)] = ra.min(rb);
    }
}

/// 收集单 region 的完整证据集（幸存 ∪ purged 快照）。
fn gather_ev(
    regions: &[TargetRegion],
    ri: usize,
    purged_by_region: &[&[usize]],
    purge: &PurgeResult,
) -> Vec<Ev> {
    let mut ev: Vec<Ev> = regions[ri]
        .placements
        .iter()
        .map(|pl| Ev {
            pl: pl.clone(),
            purged: false,
        })
        .collect();
    for &pi in purged_by_region[ri] {
        let pp = &purge.purged[pi];
        ev.push(Ev {
            pl: pp.placement.clone(),
            purged: true,
        });
    }
    // 行序 = (起点, 长度降序, contig)：分簇与合并迭代与输入顺序无关。
    ev.sort_by_key(|e| (e.pl.start, std::cmp::Reverse(e.pl.len), e.pl.contig));
    ev
}

/// 全位点召回。返回 `(逐 region 结果, c_est)`：两遍制——先扫每点深度定
/// 标尺（q75/P），再逐点分簇判定。`coverage_peak_fallback`：有证据位点
/// 少于 3 个时退回 λ/2 先验（λ 未知则 1.0，表内如实低深度）。
pub fn recall_regions(
    regions: &[TargetRegion],
    purge: &PurgeResult,
    contigs: &[Unitig],
    p: &PloidyParams,
    coverage_peak_fallback: f64,
) -> (Vec<LocusRecall>, f64) {
    // purged 按 region 预分组（一次线性扫描）。
    let mut by_region: Vec<Vec<usize>> = vec![Vec::new(); regions.len()];
    for (i, pp) in purge.purged.iter().enumerate() {
        if pp.region < regions.len() {
            by_region[pp.region].push(i);
        }
    }
    let refs: Vec<&[usize]> = by_region.iter().map(Vec::as_slice).collect();

    // pass 1：每点深度。
    let mut depths: Vec<f64> = Vec::with_capacity(regions.len());
    for ri in 0..regions.len() {
        let ev = gather_ev(regions, ri, &refs, purge);
        let win = regions[ri].def.end - regions[ri].def.start;
        depths.push(
            ev.iter()
                .map(|e| contigs[e.pl.contig].cov_mean * clip_len(&e.pl, win))
                .sum(),
        );
    }
    let mut nz: Vec<f64> = depths.iter().copied().filter(|d| *d > 0.0).collect();
    let c_est = if nz.len() >= 2 {
        nz.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
        // nearest-rank q75：小样本偏上取值，宁高估单拷贝深度（分簇剂量偏小
        // → 少报方向）也不低估（→ 多报方向）。
        let q75 = nz[(nz.len() as f64 * 0.75).ceil() as usize - 1];
        q75 / p.ploidy as f64
    } else if coverage_peak_fallback > 0.0 {
        coverage_peak_fallback / 2.0
    } else {
        1.0
    };

    // pass 2：逐点召回。
    let mut out = Vec::with_capacity(regions.len());
    for ri in 0..regions.len() {
        let ev = gather_ev(regions, ri, &refs, purge);
        let win = regions[ri].def.end - regions[ri].def.start;
        let mut rec = recall_one(ri, &ev, contigs, win, c_est, p);
        // 召回成功后补分簇共识（Recalled 才有序列，口径见 write 侧）。
        if rec.verdict == Verdict::Recalled {
            let cons: Vec<Option<Vec<u8>>> = rec
                .parts
                .iter()
                .map(|pt| {
                    Some(part_consensus(pt, &ev, contigs, win, p.min_majority))
                })
                .collect();
            for (pt, c) in rec.parts.iter_mut().zip(cons) {
                pt.consensus = c;
            }
        }
        out.push(rec);
    }
    (out, c_est)
}

/// 分簇列投票共识：只统计该分簇成员摆放，逐列多数否则 N（同主共识制式，
/// 但**不含 gapfill/local-asm 补洞层**——等位序列只由直接摆放证据投票）。
fn part_consensus(
    part: &AllelePart,
    ev: &[Ev],
    contigs: &[Unitig],
    win_len: i64,
    min_majority: f64,
) -> Vec<u8> {
    let len = win_len.max(0) as usize;
    let mut counts: Vec<[u32; 4]> = vec![[0u32; 4]; len];
    for e in ev {
        if !part.contigs.contains(&e.pl.contig) {
            continue;
        }
        let u = &contigs[e.pl.contig];
        let s: std::borrow::Cow<'_, [u8]> = if e.pl.flip {
            std::borrow::Cow::Owned(revcomp_seq(&u.seq))
        } else {
            std::borrow::Cow::Borrowed(&u.seq[..])
        };
        for (i, &b) in s.iter().enumerate() {
            let rp = e.pl.start + i as i64;
            if rp < 0 || rp >= win_len {
                continue;
            }
            if let Some(bi) = bidx(b) {
                counts[rp as usize][bi] += 1;
            }
        }
    }
    let mut seq = Vec::with_capacity(len);
    for c in &counts {
        let total = c[0] + c[1] + c[2] + c[3];
        let best = (0..4).max_by_key(|j| c[*j]).unwrap_or(0);
        if total == 0 || (c[best] as f64) / (total as f64) < min_majority {
            seq.push(b'N');
        } else {
            seq.push(b"ACGT"[best]);
        }
    }
    seq
}

/// 单点召回：分簇 → 不可判合并 → 剂量 → 四律判定。
fn recall_one(
    region: usize,
    ev: &[Ev],
    contigs: &[Unitig],
    win_len: i64,
    c_est: f64,
    p: &PloidyParams,
) -> LocusRecall {
    let n_direct = ev.iter().filter(|e| !e.purged).count();
    let n_purged = ev.len() - n_direct;
    let total_depth: f64 = ev
        .iter()
        .map(|e| contigs[e.pl.contig].cov_mean * clip_len(&e.pl, win_len))
        .sum();
    let dosage_total = total_depth / c_est;
    let empty = |verdict: Verdict| LocusRecall {
        region,
        verdict,
        n_alleles: 0,
        dosage_total,
        parts: Vec::new(),
        n_direct,
        n_purged,
    };
    let expect = p.ploidy as f64 * c_est;
    if total_depth <= 0.0 || total_depth < 0.25 * expect {
        return empty(Verdict::Absence);
    }
    if dosage_total > p.ploidy as f64 + 0.5 {
        return empty(Verdict::Ambig); // 铁律 3 上界：深度超声明倍性
    }

    // ---- 分簇：零错配可比对 → 同簇 ----
    let n = ev.len();
    let mut uf: Vec<usize> = (0..n).collect();
    let mut comparable: Vec<(usize, usize)> = Vec::new(); // 成功比对的摆放对
    let mut het_pairs: Vec<(usize, usize, usize)> = Vec::new(); // (i,j,错配数)
    for i in 0..n {
        for j in i + 1..n {
            let (a, b) = (&ev[i].pl, &ev[j].pl);
            if !(matches!(a.source, PlacementSource::Dna)
                && matches!(b.source, PlacementSource::Dna))
            {
                continue; // 蛋白/PE 坐标非逐碱基精确：参与剂量不参与分簇
            }
            if let Some((ident, valid, _)) = pair_identity(
                &contigs[a.contig],
                a,
                &contigs[b.contig],
                b,
                0.0,
                p.min_overlap_bp,
                p.min_complexity,
                p.max_shift,
            ) {
                comparable.push((i, j));
                let m = (ident * valid as f64).round() as usize;
                let hets = valid.saturating_sub(m);
                if hets == 0 {
                    uf_union(&mut uf, i, j);
                } else {
                    het_pairs.push((i, j, hets));
                }
            }
        }
    }
    for x in 0..n {
        uf_find(&mut uf, x);
    }

    // ---- 组件（含 fragmented 合并标志）----
    let mut comps: Vec<(Vec<usize>, bool)> = Vec::new(); // (members, fragmented)
    for (i, &r) in uf.iter().enumerate() {
        match comps.iter_mut().find(|(m, _)| m[0] == r) {
            Some((m, _)) => m.push(i),
            None => comps.push((vec![i], false)),
        }
    }
    for (m, _) in comps.iter_mut() {
        m.sort_unstable();
    }
    comps.sort_by_key(|(m, _)| m[0]);
    // 不可判合并：两组件间零条成功比对 = 无法证明不同 → 合并记碎片链。
    // 零错配关系已进并查集，可判关系不消失，合并只减不增，轮次有限。
    loop {
        let mut hit: Option<(usize, usize)> = None;
        'outer: for ai in 0..comps.len() {
            for bi in ai + 1..comps.len() {
                let linked = comparable.iter().any(|(i, j)| {
                    (comps[ai].0.contains(i) && comps[bi].0.contains(j))
                        || (comps[ai].0.contains(j) && comps[bi].0.contains(i))
                });
                if !linked {
                    hit = Some((ai, bi));
                    break 'outer;
                }
            }
        }
        let Some((ai, bi)) = hit else { break };
        let (mut m, _) = comps.remove(bi);
        m.append(&mut comps[ai].0);
        m.sort_unstable();
        comps[ai].0 = m;
        comps[ai].1 = true;
    }

    // ---- 剂量 + 跨簇错配计数 ----
    let mut parts: Vec<AllelePart> = Vec::new();
    for (members, fragmented) in &comps {
        let depth: f64 = members
            .iter()
            .map(|i| contigs[ev[*i].pl.contig].cov_mean * clip_len(&ev[*i].pl, win_len))
            .sum();
        let het_sites: usize = het_pairs
            .iter()
            .filter(|(i, j, _)| {
                (members.contains(i) && !members.contains(j))
                    || (members.contains(j) && !members.contains(i))
            })
            .map(|(_, _, h)| *h)
            .sum();
        let mut ids: Vec<usize> = members.iter().map(|i| ev[*i].pl.contig).collect();
        ids.sort_unstable();
        ids.dedup();
        parts.push(AllelePart {
            contigs: ids,
            depth,
            dosage: depth / c_est,
            het_sites,
            fragmented: *fragmented,
            consensus: None,
        });
    }

    // ---- 铁律 2/3：门槛 + 降序 + 截断 ----
    let mut kept: Vec<AllelePart> = parts
        .into_iter()
        .filter(|pt| pt.dosage >= p.min_dosage)
        .collect();
    kept.sort_by(|a, b| {
        b.dosage
            .partial_cmp(&a.dosage)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.contigs[0].cmp(&b.contigs[0]))
    });

    // ---- 判定（铁律 4 用截断前的完整证据集评，截断是呈现层的事）----
    let mut verdict = if kept.len() >= 2 {
        let sum_round: f64 = kept.iter().map(|pt| pt.dosage.round().max(0.0)).sum();
        // 整数化互洽：分簇份数之和 vs 总份数，两个读数差 ≥2 → ambig
        if (sum_round - dosage_total.round()).abs() >= 2.0 {
            Verdict::Ambig
        } else {
            Verdict::Recalled
        }
    } else {
        match kept.first() {
            Some(pt) if pt.dosage > 1.5 => Verdict::Collapsed,
            _ => Verdict::Single,
        }
    };
    // 缺份方向如实降级（绝不虚报方向不受影响；单拷贝在 P≥4 声明下即缺份）。
    if matches!(
        verdict,
        Verdict::Recalled | Verdict::Collapsed | Verdict::Single
    ) && total_depth < 0.6 * expect
    {
        verdict = Verdict::LowDepth;
    }
    kept.truncate(p.ploidy);
    let n_alleles = kept.len();
    if verdict == Verdict::Ambig {
        return empty(Verdict::Ambig);
    }
    LocusRecall {
        region,
        verdict,
        n_alleles,
        dosage_total,
        parts: kept,
        n_direct,
        n_purged,
    }
}

/// `out.ploidy.tsv`（契约 `#ploidy v1`）。返回 (行数, recalled 行数)。
pub fn write_ploidy_tsv(
    path: &Path,
    seqid_names: &[String],
    regions: &[TargetRegion],
    recalls: &[LocusRecall],
    p: &PloidyParams,
) -> Result<(usize, usize), CommonError> {
    let f = crate::phase::create_with_parent(path)?;
    let mut w = std::io::BufWriter::new(f);
    writeln!(w, "#ploidy v1")?;
    writeln!(w, "#columns\tregion\tseqid\tstart\tend\tploidy\tn_alleles\tdosage_total\tverdict\thet_sites\talleles\tevidence\tfragmented")?;
    let mut n_recalled = 0usize;
    for rec in recalls {
        let r = &regions[rec.region];
        let name = seqid_names
            .get(r.def.seqid_idx)
            .cloned()
            .unwrap_or_else(|| format!("seq{}", r.def.seqid_idx));
        let alleles = rec
            .parts
            .iter()
            .enumerate()
            .map(|(i, pt)| format!("A{}:d{:.2}", i + 1, pt.dosage))
            .collect::<Vec<_>>()
            .join(";");
        let het: usize = rec.parts.iter().map(|pt| pt.het_sites).sum();
        let frag = rec.parts.iter().any(|pt| pt.fragmented);
        n_recalled += (rec.verdict == Verdict::Recalled) as usize;
        writeln!(
            w,
            "locus{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\tdirect:{}/purged:{}\t{}",
            rec.region + 1,
            name,
            r.def.start,
            r.def.end,
            p.ploidy,
            rec.n_alleles,
            rec.dosage_total,
            rec.verdict.as_str(),
            het,
            if alleles.is_empty() { "-" } else { &alleles },
            rec.n_direct,
            rec.n_purged,
            u8::from(frag),
        )?;
    }
    w.flush()?;
    Ok((recalls.len(), n_recalled))
}

/// `out.ploidy_alleles.fa`：仅 `recalled` 位点的分簇共识逐条写出
/// （collapse/single 不出序列——铁律 1 的产物面兑现）。返回条数。
pub fn write_ploidy_alleles(
    path: &Path,
    seqid_names: &[String],
    regions: &[TargetRegion],
    recalls: &[LocusRecall],
) -> Result<usize, CommonError> {
    let f = crate::phase::create_with_parent(path)?;
    let mut w = std::io::BufWriter::new(f);
    let mut n = 0usize;
    for rec in recalls {
        if rec.verdict != Verdict::Recalled {
            continue;
        }
        let r = &regions[rec.region];
        let name = seqid_names
            .get(r.def.seqid_idx)
            .cloned()
            .unwrap_or_else(|| format!("seq{}", r.def.seqid_idx));
        for (i, pt) in rec.parts.iter().enumerate() {
            let Some(cs) = &pt.consensus else { continue };
            writeln!(
                w,
                ">locus{}_A{} seqid={} dosage={:.2} het={} fragmented={} contigs={}",
                rec.region + 1,
                i + 1,
                name,
                pt.dosage,
                pt.het_sites,
                u8::from(pt.fragmented),
                pt.contigs.len(),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::allele::{PurgeClass, PurgedPlacement};
    use crate::target::RegionDef;

    fn unitig(seq: &[u8], cov: f64) -> Unitig {
        Unitig {
            seq: seq.to_vec(),
            cov_min: cov as u16,
            cov_mean: cov,
            cov_max: cov as u16,
            n_kmers: seq.len().saturating_sub(24),
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    fn pl(contig: usize, start: i64, len: usize) -> TargetPlacement {
        TargetPlacement {
            contig,
            start,
            len,
            flip: false,
            anchors: 20,
            source: PlacementSource::Dna,
        }
    }

    fn region(start: i64, end: i64, placements: Vec<TargetPlacement>) -> TargetRegion {
        TargetRegion {
            def: RegionDef {
                seqid_idx: 0,
                start,
                end,
                genes: Vec::new(),
            },
            seq: Vec::new(),
            depth_sum: 0,
            covered: 0,
            placements,
        }
    }

    /// 确定性 xorshift 伪随机"编码风"序列（保证 8-mer 复杂度过门）。
    fn seq_of(seed: u64, len: usize) -> Vec<u8> {
        const A: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut x = seed | 1;
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                A[(x % 4) as usize]
            })
            .collect()
    }

    /// 在指定位置换碱基（错配位点 = 等位差异）。
    fn mutate(s: &[u8], pos: &[usize]) -> Vec<u8> {
        let mut v = s.to_vec();
        for &p in pos {
            v[p] = match v[p] {
                b'A' => b'C',
                b'C' => b'A',
                b'G' => b'T',
                _ => b'G',
            };
        }
        v
    }

    fn params(ploidy: usize) -> PloidyParams {
        PloidyParams {
            ploidy,
            ..PloidyParams::default()
        }
    }

    /// 单点召回测试桥：注入固定 c_est（剂量单位 = cov×bp，标定单位一致）。
    fn one(contigs: &[Unitig], mut reg: TargetRegion, c_est: f64, p: &PloidyParams) -> LocusRecall {
        reg.placements.sort_by_key(|x| (x.start, std::cmp::Reverse(x.len), x.contig));
        let ev: Vec<Ev> = reg
            .placements
            .iter()
            .map(|x| Ev {
                pl: x.clone(),
                purged: false,
            })
            .collect();
        recall_one(0, &ev, contigs, reg.def.end - reg.def.start, c_est, p)
    }

    #[test]
    fn recalled_two_equal_alleles() {
        // P=4 双等位 2:2（cov 2.0 各 = 每簇 2 份，c_est=300=1 份深度）。
        let base = seq_of(7, 300);
        let alt = mutate(&base, &[50, 120, 260]);
        let c = [unitig(&base, 2.0), unitig(&alt, 2.0)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)]),
            300.0,
            &params(4),
        );
        assert_eq!(rec.verdict, Verdict::Recalled);
        assert_eq!(rec.n_alleles, 2);
        assert!(rec.parts.iter().all(|pt| pt.het_sites == 3));
        assert!((rec.dosage_total - 4.0).abs() < 0.01);
    }

    #[test]
    fn identical_copies_collapse_not_duplicated() {
        // 铁律 1：纯合位点 = 一条覆盖 P 份的 contig（cov 4.0，单摆放）。
        let base = seq_of(11, 300);
        let c = [unitig(&base, 4.0)];
        let rec = one(&c, region(0, 300, vec![pl(0, 0, 300)]), 300.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Collapsed);
        assert_eq!(rec.n_alleles, 1);
        assert!((rec.parts[0].dosage - 4.0).abs() < 0.01);
    }

    #[test]
    fn subthreshold_partition_rejected() {
        // 铁律 2：0.4 份噪声簇不独立入账（c_est=150）。
        let base = seq_of(13, 300);
        let noise_pos: Vec<usize> = (10..70).collect();
        let noise = mutate(&base, &noise_pos);
        let c = [unitig(&base, 1.8), unitig(&noise, 0.2)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)]),
            150.0,
            &params(4),
        );
        assert_eq!(rec.n_alleles, 1);
        assert!(matches!(rec.verdict, Verdict::Collapsed | Verdict::LowDepth));
    }

    #[test]
    fn partitions_over_declared_ploidy_ambig() {
        // 铁律 3：6 条各 1 份的可区分簇 vs 声明 P=4 → 矛盾如实 ambig，
        // 绝不静默截成 recalled×4（把矛盾藏进呈现层就是谎报的孪生兄弟）。
        let base = seq_of(17, 400);
        let mut c = Vec::new();
        let mut pls = Vec::new();
        for i in 0..6 {
            let pos: Vec<usize> = (0..6).map(|t| 30 + t * 40 + i * 5).collect();
            c.push(unitig(&mutate(&base, &pos), 0.7));
            pls.push(pl(i, 0, 400));
        }
        let rec = one(&c, region(0, 400, pls), 280.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Ambig);
        assert_eq!(rec.n_alleles, 0);
        // 同一证据声明 P=6 → 自洽 recalled×6。
        let rec6 = one(
            &c,
            region(
                0,
                400,
                (0..6).map(|i| pl(i, 0, 400)).collect(),
            ),
            280.0,
            &params(6),
        );
        assert_eq!(rec6.verdict, Verdict::Recalled);
        assert_eq!(rec6.n_alleles, 6);
    }

    #[test]
    fn integer_inconsistency_ambig() {
        // 铁律 4：4×1.4 份（Σround=4 vs round(5.6)=6 差 2）→ ambig 不出序列。
        let base = seq_of(19, 400);
        let mut c = Vec::new();
        let mut pls = Vec::new();
        for i in 0..4 {
            let pos: Vec<usize> = (0..8).map(|t| 20 + t * 45 + i * 7).collect();
            c.push(unitig(&mutate(&base, &pos), 1.4));
            pls.push(pl(i, 0, 400));
        }
        let rec = one(&c, region(0, 400, pls), 400.0, &params(6));
        assert_eq!(rec.verdict, Verdict::Ambig);
        assert_eq!(rec.n_alleles, 0);
    }

    #[test]
    fn over_ploidy_depth_ambig() {
        // 铁律 3 上界对偶：深度 5.3 份 vs 声明 P=4（+0.5 线）→ ambig。
        let base = seq_of(21, 300);
        let c = [unitig(&base, 5.3)];
        let rec = one(&c, region(0, 300, vec![pl(0, 0, 300)]), 300.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Ambig);
    }

    #[test]
    fn simplex_pair_1_of_4() {
        // simplex：1:3 两条可区分等位 → recalled，剂量 ≈1/≈3。
        let base = seq_of(23, 300);
        let alt = mutate(&base, &[40, 90]);
        let c = [unitig(&base, 3.0), unitig(&alt, 1.0)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 300), pl(1, 0, 300)]),
            300.0,
            &params(4),
        );
        assert_eq!(rec.verdict, Verdict::Recalled);
        assert!((rec.parts[0].dosage - 3.0).abs() < 0.01);
        assert!((rec.parts[1].dosage - 1.0).abs() < 0.01);
    }

    #[test]
    fn empty_absent_and_lowdepth_honest() {
        let c = [unitig(&seq_of(29, 300), 1.0)];
        // 零摆放 → absence。
        let r0 = one(&c, region(0, 300, Vec::new()), 300.0, &params(4));
        assert_eq!(r0.verdict, Verdict::Absence);
        // 深度 <0.25·P·c → absence（P=4，cov0.5·300=150 <300·… 0.25·1200=300）。
        let cl = [unitig(&seq_of(31, 300), 0.5)];
        let r1 = one(&cl, region(0, 300, vec![pl(0, 0, 300)]), 300.0, &params(4));
        assert_eq!(r1.verdict, Verdict::Absence);
        // 单拷贝位点（声明 P=4）：1 份 = 缺 3 份 → lowdepth 如实降级。
        let r2 = one(&c, region(0, 300, vec![pl(0, 0, 300)]), 300.0, &params(4));
        assert_eq!(r2.verdict, Verdict::LowDepth);
        assert!((r2.dosage_total - 1.0).abs() < 0.01);
    }

    #[test]
    fn unlinked_fragments_never_inflate() {
        // 反虚报核心：窗口不相交的两段（无法证明不同）合并为一簇，
        // 绝不报 recalled×2；剂量如实合计。
        let a = seq_of(33, 150);
        let b = seq_of(37, 150);
        let c = [unitig(&a, 2.0), unitig(&b, 2.0)];
        let rec = one(
            &c,
            region(0, 300, vec![pl(0, 0, 150), pl(1, 150, 150)]),
            300.0,
            &params(4),
        );
        assert_eq!(rec.n_alleles, 1);
        assert!(rec.parts[0].fragmented);
        assert!(!matches!(rec.verdict, Verdict::Recalled));
    }

    #[test]
    fn purged_alt_evidence_splits_locus() {
        // purge 快照回收：幸存 primary 与被删 alt（错配 2 处）分成两簇。
        let base = seq_of(41, 300);
        let alt = mutate(&base, &[60, 200]);
        let c = [unitig(&base, 2.0), unitig(&alt, 2.0)];
        let ev = vec![
            Ev {
                pl: pl(0, 0, 300),
                purged: false,
            },
            Ev {
                pl: pl(1, 0, 300),
                purged: true,
            },
        ];
        let rec = recall_one(0, &ev, &c, 300, 300.0, &params(4));
        assert_eq!(rec.verdict, Verdict::Recalled);
        assert_eq!(rec.n_purged, 1);
        assert_eq!(rec.n_direct, 1);
    }

    #[test]
    fn deterministic_under_ev_input_order() {
        // ev 乱序（union-find 归并方向、组件枚举顺序都不影响输出）。
        let base = seq_of(43, 300);
        let x = mutate(&base, &[50]);
        let y = mutate(&base, &[200]);
        let c = [unitig(&x, 2.5), unitig(&y, 1.5)];
        let run = |order: [Ev; 2]| {
            let r = recall_one(0, &order, &c, 300, 300.0, &params(4));
            (
                r.verdict,
                r.n_alleles,
                r.parts.iter().map(|p| p.dosage).collect::<Vec<_>>(),
                r.parts.iter().map(|p| p.het_sites).collect::<Vec<_>>(),
            )
        };
        let a = run([
            Ev { pl: pl(0, 0, 300), purged: false },
            Ev { pl: pl(1, 0, 300), purged: false },
        ]);
        let b = run([
            Ev { pl: pl(1, 0, 300), purged: false },
            Ev { pl: pl(0, 0, 300), purged: false },
        ]);
        assert_eq!(a, b);
    }

    #[test]
    fn full_pipeline_calibrates_and_recalls() {
        // recall_regions：q75 标定 + purged 归组 + 序列共识产出 + 表头契约。
        let base = seq_of(43, 300);
        let alt = mutate(&base, &[50, 120, 260]);
        let homo = seq_of(47, 300);
        let c = [
            unitig(&base, 2.0),
            unitig(&alt, 2.0),
            unitig(&homo, 4.0),
        ];
        let regions = vec![
            region(0, 300, vec![pl(0, 0, 300)]), // alt 在 purge 快照里
            region(0, 300, vec![pl(2, 0, 300)]),
            region(0, 300, Vec::new()),
        ];
        let purge = PurgeResult {
            purged: vec![PurgedPlacement {
                region: 0,
                placement: pl(1, 0, 300),
                primary_contig: 0,
                class: PurgeClass::Allelic,
                identity: 0.99,
                overlap_bp: 300,
                shift: 0,
                het_sites: 3,
            }],
            ..PurgeResult::default()
        };
        let (recalls, c_est) = recall_regions(&regions, &purge, &c, &params(4), 0.0);
        // 两有位点深度均 1200 → q75=1200 → c_est=300。
        assert!((c_est - 300.0).abs() < 0.01);
        assert_eq!(recalls[0].verdict, Verdict::Recalled);
        assert_eq!(recalls[0].parts.len(), 2);
        assert!(recalls[0].parts.iter().all(|pt| pt.consensus.is_some()));
        assert_eq!(recalls[1].verdict, Verdict::Collapsed);
        assert_eq!(recalls[2].verdict, Verdict::Absence);
        // 写出面：表头契约 + recalled 才进 fasta。
        let dir = std::env::temp_dir().join(format!("r2g_ploidy_test_{}", std::process::id()));
        let names = vec!["chr1".to_string()];
        let (nrow, nrec) =
            write_ploidy_tsv(&dir.join("p.tsv"), &names, &regions, &recalls, &params(4)).unwrap();
        assert_eq!((nrow, nrec), (3, 1));
        let tsv = std::fs::read_to_string(dir.join("p.tsv")).unwrap();
        assert!(tsv.starts_with("#ploidy v1\n"));
        let nfa = write_ploidy_alleles(&dir.join("p.fa"), &names, &regions, &recalls).unwrap();
        assert_eq!(nfa, 2);
        std::fs::remove_dir_all(&dir).ok();
    }
}

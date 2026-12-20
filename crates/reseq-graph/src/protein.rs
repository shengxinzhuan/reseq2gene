//! 蛋白层面的招募（BUSCO/tblastn 思路的轻量实现）。
//!
//! 参考 GFF 的 CDS → 按相位翻译为肽段 → 建氨基酸 k-mer 索引；
//! 每条 contig 做 6 帧翻译，用保守氨基酸 k-mer 锚定回参考 CDS，
//! 再由 CDS 的基因组坐标反推 contig 在参考上的起点/朝向。
//!
//! 与 DNA k-mer 锚定相比，同义突变不改变肽段，部分非同义替换也只破坏
//! 邻近少数 k-mer，因此对近缘甚至中等距离物种更稳。

use std::collections::HashMap;
use std::path::Path;

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use reseq_common::error::CommonError;

use crate::builder::revcomp_seq;
use crate::target::{cluster_stats_in_place, parse_attrs, RefRecord, RegionDef};

#[derive(Debug, Clone)]
pub struct ProteinParams {
    /// 氨基酸 k-mer 大小（默认 5）。
    pub k: usize,
    pub min_anchors: usize,
    pub cluster_tol: i64,
}

impl Default for ProteinParams {
    fn default() -> Self {
        ProteinParams {
            k: 5,
            min_anchors: 2,
            cluster_tol: 45,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Cds {
    pub seqid: String,
    pub start: i64, // 0-based inclusive
    pub end: i64,   // exclusive
    pub minus: bool,
    pub phase: usize,
    pub parent: String,
}

/// 解析 GFF3/GTF 的 CDS 特征。
pub fn parse_cds(path: &Path) -> Result<Vec<Cds>, CommonError> {
    let mut text = String::new();
    {
        use std::io::Read;
        let mut r = reseq_common::io_util::open_maybe_gz(path)?;
        r.read_to_string(&mut text)?;
    }
    let mut out = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            return Err(CommonError::Param(format!("GFF 第{}行字段不足 9 列", ln + 1)));
        }
        if f[2] != "CDS" {
            continue;
        }
        let start1: i64 = f[3]
            .parse()
            .map_err(|_| CommonError::Param(format!("GFF 第{}行 CDS start 非整数", ln + 1)))?;
        if start1 <= 0 {
            return Err(CommonError::Param(format!("GFF 第{}行 CDS start 必须 ≥1", ln + 1)));
        }
        let start = start1 - 1;
        let end: i64 = f[4]
            .parse()
            .map_err(|_| CommonError::Param(format!("GFF 第{}行 CDS end 非整数", ln + 1)))?;
        if end <= start {
            return Err(CommonError::Param(format!("GFF 第{}行 CDS end <= start", ln + 1)));
        }
        let phase = f[7].parse::<usize>().unwrap_or(0) % 3;
        let attrs = parse_attrs(f[8]);
        let parent = attrs
            .get("Parent")
            .or_else(|| attrs.get("gene_id"))
            .or_else(|| attrs.get("ID"))
            .cloned()
            .unwrap_or_default();
        out.push(Cds {
            seqid: f[0].to_string(),
            start,
            end,
            minus: f[6].starts_with('-'),
            phase,
            parent,
        });
    }
    Ok(out)
}

const CODON_TABLE: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

#[inline]
fn base_code(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
pub(crate) fn codon_aa(c: &[u8]) -> u8 {
    match (base_code(c[0]), base_code(c[1]), base_code(c[2])) {
        (Some(a), Some(b), Some(d)) => {
            let aa = CODON_TABLE[(a << 4) | (b << 2) | d];
            aa_code(aa)
        }
        _ => 31,
    }
}

#[inline]
fn aa_code(a: u8) -> u8 {
    match a {
        b'A' => 0,
        b'C' => 1,
        b'D' => 2,
        b'E' => 3,
        b'F' => 4,
        b'G' => 5,
        b'H' => 6,
        b'I' => 7,
        b'K' => 8,
        b'L' => 9,
        b'M' => 10,
        b'N' => 11,
        b'P' => 12,
        b'Q' => 13,
        b'R' => 14,
        b'S' => 15,
        b'T' => 16,
        b'V' => 17,
        b'W' => 18,
        b'Y' => 19,
        _ => 31, // stop / unknown
    }
}

fn translate_codes(dna: &[u8], skip: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(dna.len() / 3);
    let mut i = skip.min(dna.len());
    while i + 3 <= dna.len() {
        out.push(codon_aa(&dna[i..i + 3]));
        i += 3;
    }
    out
}

#[derive(Debug, Clone, Copy)]
struct CdsMeta {
    region: u32,
    start: i64,
    end: i64,
    minus: bool,
    phase: usize,
}

/// 预展开的蛋白锚点命中：`tag = (region << 1) | minus`，`base = g - region.start`
/// （`g` 为该 5-mer 对应参考 CDS 起点坐标）。每条 contig 只需加减查询偏移
/// 即得 region 坐标，避免内层随机访问 `metas`/`regions`。
#[derive(Clone, Copy)]
struct ProteinHit {
    base: i64,
    tag: u32,
}

impl ProteinHit {
    #[inline]
    fn region(self) -> u32 {
        self.tag >> 1
    }
    #[inline]
    fn minus(self) -> bool {
        self.tag & 1 != 0
    }
}

pub struct ProteinIndex {
    pub k: usize,
    hits: FxHashMap<u64, Vec<ProteinHit>>,
    metas: Vec<CdsMeta>,
}

const MAX_HITS: u32 = 256;

impl ProteinIndex {
    pub fn build(refs: &[RefRecord], cds: &[Cds], regions: &[RegionDef], k: usize) -> Self {
        assert!((2..=12).contains(&k), "protein k must be in [2,12]");
        // 每个 seqid 的 region 区间（用于把 CDS 映射到目标区）
        let mut per_seq: Vec<Vec<(i64, i64, u32)>> = vec![Vec::new(); refs.len()];
        for (rid, r) in regions.iter().enumerate() {
            per_seq[r.seqid_idx].push((r.start, r.end, rid as u32));
        }
        for v in &mut per_seq {
            v.sort_unstable_by_key(|x| x.0);
        }
        let seq_idx: HashMap<&str, usize> = refs
            .iter()
            .enumerate()
            .map(|(i, r)| (r.accession.as_str(), i))
            .collect();

        // 先筛出落在目标区内的 CDS，并记录元数据
        let mut metas: Vec<CdsMeta> = Vec::new();
        let mut payloads: Vec<(usize, usize, usize)> = Vec::new(); // (ref_idx, start, end) + phase/minus in meta
        let mut skipped = 0usize;
        for c in cds {
            let Some(&si) = seq_idx.get(c.seqid.as_str()) else {
                skipped += 1;
                continue;
            };
            if c.start < 0 || c.end as usize > refs[si].seq.len() {
                skipped += 1;
                continue;
            }
            let mid = (c.start + c.end) / 2;
            let list = &per_seq[si];
            let pos = list.partition_point(|x| x.0 <= mid);
            let region = if pos > 0 {
                let (s, e, rid) = list[pos - 1];
                if mid < e && mid >= s {
                    Some(rid)
                } else {
                    None
                }
            } else {
                None
            };
            let Some(rid) = region else {
                skipped += 1;
                continue;
            };
            metas.push(CdsMeta {
                region: rid,
                start: c.start,
                end: c.end,
                minus: c.minus,
                phase: c.phase,
            });
            payloads.push((si, c.start as usize, c.end as usize));
        }
        let _ = skipped;

        let mask = (1u64 << (5 * k)) - 1;
        let peptide = |p: &(usize, usize, usize), meta: &CdsMeta| -> Vec<u8> {
            let dna = &refs[p.0].seq[p.1..p.2];
            let owned;
            let oriented: &[u8] = if meta.minus {
                owned = revcomp_seq(dna);
                &owned
            } else {
                dna
            };
            translate_codes(oriented, meta.phase)
        };

        // 第一遍：统计每个 k-mer 的出现次数，过滤低复杂度/超家族重复。
        // CDS 条数可达数十万：map-reduce 并行（计数加法与顺序无关）。
        let pchunk = (payloads.len() / (rayon::current_num_threads() * 8).max(1) / 4 + 1).max(16);
        let counts: FxHashMap<u64, u32> = payloads
            .par_chunks(pchunk)
            .zip(metas.par_chunks(pchunk))
            .map(|(ps, ms)| {
                let mut m = FxHashMap::<u64, u32>::default();
                for (p, meta) in ps.iter().zip(ms.iter()) {
                    let aa = peptide(p, meta);
                    let mut code = 0u64;
                    let mut valid = 0usize;
                    for &a in &aa {
                        if a >= 20 {
                            code = 0;
                            valid = 0;
                            continue;
                        }
                        code = ((code * 32) + a as u64) & mask;
                        valid += 1;
                        if valid >= k {
                            *m.entry(code).or_insert(0) += 1;
                        }
                    }
                }
                m
            })
            .collect::<Vec<_>>()
            .into_iter()
            .reduce(|mut a, b| {
                for (key, v) in b {
                    *a.entry(key).or_insert(0) += v;
                }
                a
            })
            .unwrap_or_default();

        // 第二遍：只索引出现次数 ≤ MAX_HITS 的 k-mer。
        // 每个 chunk 产局部 hits，reduce 按 chunk 顺序拼接 → 每键 posting
        // 仍是 payload 输入序（与串行版逐字节一致）。
        let chunk_hits: Vec<FxHashMap<u64, Vec<ProteinHit>>> = payloads
            .par_chunks(pchunk)
            .zip(metas.par_chunks(pchunk))
            .map(|(ps, ms)| {
                let mut h = FxHashMap::<u64, Vec<ProteinHit>>::default();
                for (p, meta) in ps.iter().zip(ms.iter()) {
                    let rstart = regions[meta.region as usize].start;
                    let aa = peptide(p, meta);
                    let mut code = 0u64;
                    let mut valid = 0usize;
                    let mut a_idx = 0usize;
                    for &a in &aa {
                        if a >= 20 {
                            code = 0;
                            valid = 0;
                            a_idx += 1;
                            continue;
                        }
                        code = ((code * 32) + a as u64) & mask;
                        valid += 1;
                        if valid >= k && counts.get(&code).copied().unwrap_or(0) <= MAX_HITS {
                            let aa_pos = (a_idx + 1 - k) as i64;
                            let g = if meta.minus {
                                meta.end - 1 - (meta.phase as i64 + 3 * aa_pos)
                            } else {
                                meta.start + meta.phase as i64 + 3 * aa_pos
                            };
                            let tag = (meta.region << 1) | u32::from(meta.minus);
                            h.entry(code).or_default().push(ProteinHit {
                                base: g - rstart,
                                tag,
                            });
                        }
                        a_idx += 1;
                    }
                }
                h
            })
            .collect();
        let mut hits: FxHashMap<u64, Vec<ProteinHit>> = FxHashMap::default();
        for h in chunk_hits {
            for (key, v) in h {
                hits.entry(key).or_default().extend(v);
            }
        }
        ProteinIndex { k, hits, metas }
    }

    /// 落在目标区内的 CDS 条数。
    pub fn cds_count(&self) -> usize {
        self.metas.len()
    }

    /// contig → (region, region 坐标起点, 是否翻转, 锚点数)。
    pub fn place_contig(
        &self,
        contig: &[u8],
        regions: &[RegionDef],
        p: &ProteinParams,
    ) -> Option<(usize, i64, bool, usize)> {
        let l = contig.len();
        if l < 3 * self.k {
            return None;
        }
        let rc = revcomp_seq(contig);
        let mask = (1u64 << (5 * self.k)) - 1;
        // 平表收集 (key=(region<<1)|flip, start)，按键排序后分组；每组用
        // 可复用缓冲做 cluster_stats。旧实现每个 (region,flip) 一次 HashMap
        // entry + Vec 分配，高命中 contig 上分配量过大。
        let mut raw: Vec<(u64, i64)> = Vec::with_capacity(l.saturating_mul(4) + 16);

        for frame in 0..6 {
            let rev = frame >= 3;
            let off = frame % 3;
            let oriented: &[u8] = if rev { &rc } else { contig };
            let mut code = 0u64;
            let mut valid = 0usize;
            let mut aa_idx = 0usize;
            let mut pos = off;
            while pos + 3 <= l {
                let a = codon_aa(&oriented[pos..pos + 3]);
                if a >= 20 {
                    code = 0;
                    valid = 0;
                    aa_idx += 1;
                    pos += 3;
                    continue;
                }
                code = ((code * 32) + a as u64) & mask;
                valid += 1;
                if valid >= self.k {
                    if let Some(list) = self.hits.get(&code) {
                        let first_aa = (aa_idx + 1 - self.k) as i64;
                        let o0 = off as i64 + 3 * first_aa;
                        for &hit in list {
                            let minus = hit.minus();
                            let start = if minus {
                                hit.base + o0 - (l as i64 - 1)
                            } else {
                                hit.base - o0
                            };
                            let flip = rev != minus;
                            let key = (u64::from(hit.region()) << 1) | u64::from(flip);
                            raw.push((key, start));
                        }
                    }
                }
                aa_idx += 1;
                pos += 3;
            }
        }
        if raw.is_empty() {
            return None;
        }
        raw.sort_unstable_by_key(|h| h.0);

        let mut best: Option<(u32, bool, usize, i64)> = None;
        let mut competitor = 0usize;
        let mut starts: Vec<i64> = Vec::new();
        let mut clusters: Vec<(usize, usize, usize)> = Vec::new();
        let mut i = 0usize;
        while i < raw.len() {
            let key = raw[i].0;
            starts.clear();
            while i < raw.len() && raw[i].0 == key {
                starts.push(raw[i].1);
                i += 1;
            }
            let rid = (key >> 1) as u32;
            let flip = key & 1 != 0;
            let (count, med, second) = if starts.len() == 1 {
                (1usize, starts[0], 0usize)
            } else {
                cluster_stats_in_place(&mut starts, p.cluster_tol, &mut clusters)
            };
            competitor = competitor.max(second);
            match best {
                Some((_, _, bc, _)) if count <= bc => {
                    competitor = competitor.max(count);
                }
                _ => {
                    if let Some((_, _, bc, _)) = best {
                        competitor = competitor.max(bc);
                    }
                    best = Some((rid, flip, count, med));
                }
            }
        }
        let (rid, flip, count, med) = best?;
        if count < p.min_anchors || count < 2 * competitor {
            return None;
        }
        if rid as usize >= regions.len() {
            return None;
        }
        let rlen = regions[rid as usize].end - regions[rid as usize].start;
        if med >= rlen || med + l as i64 <= 0 {
            return None;
        }
        Some((rid as usize, med, flip, count))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::target::Gene;

    fn lcg(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x >> 33
        }
    }

    fn rand_dna(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = lcg(seed);
        (0..n).map(|_| b"ACGT"[rng() as usize % 4]).collect()
    }

    fn rand_cds(n_codons: usize, seed: u64) -> Vec<u8> {
        // 随机密码子但避开 stop（TAA/TAG/TGA）
        let mut rng = lcg(seed);
        let mut out = Vec::with_capacity(n_codons * 3);
        for _ in 0..n_codons {
            loop {
                let c = [
                    b"ACGT"[rng() as usize % 4],
                    b"ACGT"[rng() as usize % 4],
                    b"ACGT"[rng() as usize % 4],
                ];
                let aa = CODON_TABLE[(base_code(c[0]).unwrap() << 4)
                    | (base_code(c[1]).unwrap() << 2)
                    | base_code(c[2]).unwrap()];
                if aa != b'*' {
                    out.extend_from_slice(&c);
                    break;
                }
            }
        }
        out
    }

    #[test]
    fn parse_cds_rejects_bad_coordinates() {
        let dir = std::env::temp_dir().join(format!("reseq_protein_cds_bad_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let gff = dir.join("bad.gff3");
        std::fs::write(
            &gff,
            "chr1\tx\tCDS\t0\t100\t.\t+\t0\tID=c1\n",
        )
        .unwrap();
        assert!(parse_cds(&gff).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn translation_basics() {
        assert_eq!(codon_aa(b"ATG"), aa_code(b'M'));
        assert_eq!(codon_aa(b"TGG"), aa_code(b'W'));
        assert_eq!(codon_aa(b"TAA"), 31);
        let aa = translate_codes(b"ATGGCCTAA", 0);
        assert_eq!(aa, vec![aa_code(b'M'), aa_code(b'A'), 31]);
    }

    #[test]
    fn protein_anchor_survives_synonymous_mutation() {
        // 参考：3000bp 非编码 + 450bp CDS + 非编码
        let mut refseq = rand_dna(800, 31);
        let cds0 = refseq.len();
        let cds = rand_cds(150, 32);
        refseq.extend_from_slice(&cds);
        let cds1 = refseq.len();
        refseq.extend_from_slice(&rand_dna(800, 33));
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let cds_rec = vec![Cds {
            seqid: "chr1".into(),
            start: cds0 as i64,
            end: cds1 as i64,
            minus: false,
            phase: 0,
            parent: "g1".into(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: (cds0 - 200) as i64,
            end: (cds1 + 200) as i64,
            genes: vec![Gene {
                seqid: "chr1".into(),
                start: cds0 as i64,
                end: cds1 as i64,
                name: "G1".into(),
                strand: '+',
            }],
        };
        let idx = ProteinIndex::build(&refs, &cds_rec, std::slice::from_ref(&region), 5);
        let p = ProteinParams::default();

        // 同义突变：每个密码子第三位换成同氨基酸的碱基（蛋白不变）
        let mut sample = cds.clone();
        for i in (0..sample.len()).step_by(3) {
            let orig = [sample[i], sample[i + 1], sample[i + 2]];
            let aa = codon_aa(&orig);
            for alt in b"ACGT" {
                if *alt == orig[2] {
                    continue;
                }
                let c = [orig[0], orig[1], *alt];
                if codon_aa(&c) == aa {
                    sample[i + 2] = *alt;
                    break;
                }
            }
        }
        let mut contig = refseq[cds0 - 100..cds0].to_vec();
        contig.extend_from_slice(&sample);
        contig.extend_from_slice(&refseq[cds1..cds1 + 100]);
        let got = idx.place_contig(&contig, &[region], &p);
        assert!(got.is_some(), "蛋白锚定应成功");
        let (rid, start, flip, anchors) = got.unwrap();
        assert_eq!(rid, 0);
        assert!(!flip);
        assert_eq!(start, 100); // region.start = cds0-200, contig 起点 = cds0-100
        assert!(anchors >= 2);
    }

    #[test]
    fn unrelated_contig_rejected() {
        let mut refseq = rand_dna(400, 41);
        let cds0 = refseq.len();
        refseq.extend_from_slice(&rand_cds(150, 42));
        let cds1 = refseq.len();
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq,
        }];
        let cds_rec = vec![Cds {
            seqid: "chr1".into(),
            start: cds0 as i64,
            end: cds1 as i64,
            minus: false,
            phase: 0,
            parent: "g".into(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: cds1 as i64,
            genes: vec![],
        };
        let idx = ProteinIndex::build(&refs, &cds_rec, std::slice::from_ref(&region), 5);
        let contig = rand_dna(450, 43);
        assert!(idx
            .place_contig(&contig, &[region], &ProteinParams::default())
            .is_none());
    }
}

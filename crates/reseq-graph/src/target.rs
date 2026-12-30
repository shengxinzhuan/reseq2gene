//! 参考引导的基因区提取（靶向 scaffold）。
//!
//! 输入：近缘种基因组 FASTA + GFF/GTF 注释 + 本样本的组装 contigs。
//! 输出：每个基因区（基因体 ± flank）的样本序列，以及每个基因体的序列。
//!
//! 思路（"先构图，再用参考当模板"）：
//! 1. 解析 GFF 的 gene（缺失时回退 mRNA/CDS）→ 区间 ±flank → 合并重叠；
//! 2. 只在目标区序列上建 canonical k-mer 索引（唯一 k-mer 才能做锚点）；
//! 3. 每条 contig 用唯一 k-mer 锚定，按 (region, 朝向) 分组聚类；
//!    只有"最佳锚点簇 ≥2× 次佳簇"才接受（拒绝重复/旁系同源歧义）；
//! 4. 把接受的 contig 按参考坐标投影到目标区（逐位点投票），
//!    无覆盖处填 N；深度不足或票数不过半处也填 N（保守）。
//!
//! 这样 contig 的排序/定向/间隙完全由参考引导，contig 本身仍提供样本碱基；
//! 参考序列不会作为碱基填入（只提供坐标），避免把近缘种序列当成样本序列。

use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use reseq_common::error::CommonError;
use reseq_common::fasta::FastaReader;
use reseq_common::io_util::open_maybe_gz;
use reseq_kmer::kmer;

use crate::allele::{self, AlleleParams, PurgeResult, PurgedPlacement};
use crate::builder::revcomp_seq;
use crate::novel_allele::{self, NovelAlleleGroup, NovelAlleleParams};
use crate::protein::{Cds, ProteinIndex, ProteinParams};
use crate::scaffold::ScaffoldLink;
use crate::types::Unitig;
use crate::ukindex::UniqueIndex;

#[derive(Debug, Clone)]
pub struct TargetParams {
    /// 锚定 k-mer 大小（近缘种建议 19–25）。
    pub seed_k: usize,
    /// 基因体两侧保留长度。
    pub flank: i64,
    /// 最少唯一锚点数。
    pub min_anchors: usize,
    /// 同一 contig 锚点聚类的坐标容差（bp）。
    pub cluster_tol: i64,
    /// 投票时最多累计的深度（防止 u16 溢出）。
    pub max_depth: u16,
    /// 多数碱基占比低于该值时输出 N（0..1）。
    pub min_majority: f64,
    /// 蛋白招募的氨基酸 k-mer 大小（默认 5）。
    pub protein_k: usize,
    /// 是否在每个 gene region 内做等位识别/清理（默认 true）。
    pub purge_alleles: bool,
    /// 判定等位所需的最低序列一致性（默认 0.90）。
    pub allele_min_identity: f64,
    /// 重叠长度至少为较短 contig 的比例（默认 0.80）。
    pub allele_min_overlap: f64,
    /// 重叠的绝对长度下限（bp，默认 60）。
    pub allele_min_bp: usize,
    /// 重叠区 8-mer 多样性下限（默认 0.50）。
    pub allele_min_complexity: f64,
    /// 一致性比较允许的坐标微调（bp，默认 10）。
    pub allele_max_shift: i64,
    /// 样本 k-mer 覆盖峰 λ（0 = 未知，跳过等位覆盖度门控）。
    pub sample_coverage_peak: f64,
    /// 等位 contig 覆盖度上限占 λ 的比例（默认 0.70）。
    pub allele_max_cov_frac: f64,
    /// 是否做"无参考同源"基因救援（PE 链接 + ORF），默认 true。
    pub novel_rescue: bool,
    /// 参与救援的 contig 最短长度（bp，默认 200）。
    pub novel_min_len: usize,
    /// ORF 救援所需的最长无终止密码子阅读框（aa，默认 90；0 关闭 ORF 通道）。
    pub novel_min_orf_aa: usize,
    /// 声明倍性 P（0 = 二倍体语义）。≥3 时 `--ploidy` 召回启用，且 purge 的
    /// 覆盖门随之重参数化：等位分支可合法携带 1..P−1 份拷贝，二倍体先验
    /// （单条等位 ≈ λ/2）会误删高剂量真等位（详见 allele::comparable_pair）。
    pub polyploid: usize,
    /// G6 purge 熔断：单 region 可扫描的等位 pair 预算（**默认 0 = 不限/旧
    /// 行为**；守卫批实测合法串联段可触 1e7，故 opt-in）。超预算的 region
    /// 放弃等位判定、摆放全保（详见 allele::purge_alleles）。
    pub allele_pair_budget: u64,
    /// PE 链接救援要求的最少一致链接数（默认 2）。
    pub novel_min_links: usize,
    /// 拼接受体蛋白通道；G3 起 CLI 默认 Some（关 = `--no-spliced`，产物逐字节
    /// 等于 G3 前默认路径）。None = 关闭：无 spliced_* JSON 键、无 .spliced.paf。
    pub spliced: Option<crate::spliced::SplicedParams>,
    /// `--pan-graph-assist` 的 P1 剂量门输入：每 region 的跨画布期望拷贝数
    /// （pan loci 跨画布最大成员数，长度 = region 数）。≥2 的 region 在等位
    /// purge 里把覆盖上限 ÷N（每份拷贝剂量平摊；串联拷贝不再被二倍体先验
    /// 误判为等位而合并，paralog 宁留勿删，详见 [`allele::purge_alleles`]）。
    /// None = 现状（默认路径逐字节不变）。
    pub expect_copies: Option<Vec<u32>>,
    /// 按锚点 offset 分段投影 DNA placement（indel 处拆成独立 colinear 块），
    /// 避免 contig 内 indel 使尾部整体错位、与相邻 contig 拼接时产生重复/缺失
    /// 碱基。默认开启（false = 逐字节旧投影行为）。
    pub indel_aware_paint: bool,
}

impl TargetParams {
    pub fn defaults() -> Self {
        TargetParams {
            seed_k: 21,
            flank: 5000,
            min_anchors: 2,
            cluster_tol: 200,
            max_depth: 10_000,
            min_majority: 0.6,
            protein_k: 5,
            purge_alleles: true,
            allele_min_identity: 0.90,
            allele_min_overlap: 0.80,
            allele_min_bp: 60,
            allele_min_complexity: 0.50,
            allele_max_shift: 10,
            sample_coverage_peak: 0.0,
            allele_max_cov_frac: 0.70,
            novel_rescue: true,
            novel_min_len: 200,
            novel_min_orf_aa: 90,
            novel_min_links: 2,
            polyploid: 0,
            allele_pair_budget: 0,
            spliced: None,
            expect_copies: None,
            indel_aware_paint: true,
        }
    }
}

#[derive(Debug, Clone)]
pub struct RefRecord {
    pub accession: String,
    pub seq: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct Gene {
    pub seqid: String,
    pub start: i64, // 0-based, inclusive
    pub end: i64,   // exclusive
    pub name: String,
    pub strand: char,
}

#[derive(Debug, Clone)]
pub struct RegionDef {
    pub seqid_idx: usize,
    pub start: i64,
    pub end: i64,
    pub genes: Vec<Gene>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlacementSource {
    /// 参考 DNA 唯一 k-mer 锚定。
    Dna,
    /// 蛋白（CDS 翻译 + 6 帧）锚定，抗同义/部分非同义突变。
    Protein,
    /// 拼接受体蛋白比对块（`--spliced`：miniprot cs 断块，见 reseq-graph::spliced）。
    Spliced,
    /// 由已锚定 contig 的 PE 链接招募。
    Pe,
    /// 无参考同源：仅由 PE 链接定位（物种特有插入/替换）。
    PeNovel,
    /// 无参考同源：未放置但具有足够长的 ORF（全局候选）。
    Orf,
    /// 坟场复活（`--pan-graph-assist`）：cleanup 败者经 pan 期望存在性锚回，
    /// 只填 N、绝不覆盖直接证据（语义同 xspecies 的诚实标注家族）。
    PanRescue,
}

impl PlacementSource {
    pub fn as_str(self) -> &'static str {
        match self {
            PlacementSource::Dna => "dna",
            PlacementSource::Protein => "protein",
            PlacementSource::Spliced => "spliced",
            PlacementSource::Pe => "pe",
            PlacementSource::PeNovel => "pe_novel",
            PlacementSource::Orf => "orf",
            PlacementSource::PanRescue => "panrescue",
        }
    }
}

#[derive(Debug, Clone)]
pub struct TargetPlacement {
    pub contig: usize,
    /// 在 region 坐标系中的起点（0 = region.start）。
    pub start: i64,
    pub len: usize,
    /// 投影序列（flip 后）内该摆放覆盖的子区间偏移（默认 0 = 覆盖整条
    /// contig）。spliced 块摆放记块起点：投影只吃 qstart..qstart+len 切片，
    /// qstart=0 且 len=全长时与旧行为逐字节等价。
    pub qstart: usize,
    pub flip: bool,
    pub anchors: usize,
    pub source: PlacementSource,
}

#[derive(Debug, Clone)]
pub struct TargetRegion {
    pub def: RegionDef,
    pub seq: Vec<u8>,
    pub depth_sum: u64,
    pub covered: u64,
    pub placements: Vec<TargetPlacement>,
}

/// 无参考同源候选的等位关系（primary/alt 分组后填写）。
#[derive(Debug, Clone)]
pub struct NovelAlleleMember {
    /// 组号（从 1 开始；仅在成组候选上存在）。
    pub group: usize,
    /// alt 对应的 primary contig；primary 自身为 None。
    pub primary_contig: Option<usize>,
    /// 与 primary 在重叠区的碱基一致性。
    pub identity: f64,
    /// 参与一致性比较的碱基数。
    pub overlap_bp: usize,
    /// 无坐标对齐参数：plus `alt = primary + offset`；reverse `alt = offset - primary`。
    pub offset: i64,
    pub reverse: bool,
}

/// 无参考同源的救援候选（单独输出，不参与主 pseudo 的投票与 purge）。
#[derive(Debug, Clone)]
pub struct NovelPlacement {
    pub contig: usize,
    /// 若由 PE 链接定位到某个 target region，则为该 region 下标。
    pub region: Option<usize>,
    /// region 坐标系下的估计起点（region=None 时无意义）。
    pub start: i64,
    pub flip: bool,
    pub links: usize,
    pub source: PlacementSource,
    /// 最长无终止阅读框长度（aa）。
    pub orf_aa: usize,
    /// 同 locus 的 primary/alt 归属；未成组时为 None。
    pub allele: Option<NovelAlleleMember>,
}

#[derive(Debug, Clone, Default)]
pub struct TargetStats {
    pub num_regions: usize,
    pub regions_with_contigs: usize,
    pub missing_regions: usize,
    pub total_region_bp: u64,
    pub covered_bp: u64,
    pub placements: usize,
    pub contigs_placed: usize,
    pub genes_skipped_unknown_seqid: usize,
    pub dna_placements: usize,
    pub protein_placements: usize,
    pub pe_placements: usize,
    pub cds_used: usize,
    // ---- spliced 通道（默认开启；--no-spliced 关闭时 JSON 无这些键）----
    pub spliced_placements: usize,
    pub spliced_contigs: usize,
    pub spliced_queries: usize,
    pub spliced_no_cs: usize,
    // ---- 等位清理 ----
    pub allele_groups: usize,
    pub purged_placements: usize,
    pub purged_contigs: usize,
    pub purged_bp: u64,
    /// contig 级等位比较得到的候选杂合位点数。
    pub het_sites: usize,
    /// G6 熔断触顶的 region 数 / 摆放数（默认路径不触顶 = 0，JSON 无痕迹）。
    pub purge_aborted_regions: usize,
    pub purge_aborted_placements: usize,
    // ---- 无参考同源救援 ----
    pub novel_pe: usize,
    pub novel_orf: usize,
    pub novel_bp: u64,
    /// 含 alt 的 novel 等位组数。
    pub novel_groups: usize,
    /// 单独输出的 novel alt 候选数/碱基数。
    pub novel_alt_contigs: usize,
    pub novel_alt_bp: u64,
    // ---- reads 补洞（--fill-gaps） ----
    pub gap_fill: bool,
    pub gap_fill_reads: u64,
    pub gap_fill_anchored: u64,
    pub gap_fill_positions: u64,
    pub gap_fill_regions: usize,
    // ---- 区域局部组装（--local-assemble） ----
    pub local_asm: bool,
    pub local_asm_reads: u64,
    pub local_asm_contigs: usize,
    pub local_asm_contig_bp: u64,
    pub local_asm_positions: u64,
    pub local_asm_regions: usize,
    // ---- pan 辅助解图（--pan-graph-assist；关闭时全 0、JSON 无痕迹）----
    /// 本画布 pan 期望存在但 manifest 覆盖不足的问题位点数（panassist::problem_regions）
    pub pan_problem_regions: usize,
    /// 坟场复活写回的 PanRescue 摆放数
    pub pan_rescue_placements: usize,
    /// 复活实际填上的 N 碱基数
    pub pan_rescue_bp: u64,
    /// 被复活触及的 region 数
    pub pan_rescue_regions: usize,
}

/// target 段内部分阶段耗时（秒）。计时常采集（开销 ns 级），但 banner 由
/// `RESEQ_DEBUG_TIMINGS` 门控；**不进任何产物**（summary JSON 手写字段不含它），
/// 全部轨道 md5 逐字节照旧。用途：钉死 Phase B 首画布 78× 冷成本的构成。
#[derive(Debug, Clone, Copy, Default)]
pub struct TargetTimings {
    pub dna_index: f64,
    pub dna_scan: f64,
    pub prot_index: f64,
    pub prot_scan: f64,
    pub spliced: f64,
    pub pe: f64,
    pub novel: f64,
    pub purge: f64,
    pub vote: f64,
}

#[derive(Debug, Clone)]
pub struct TargetResult {
    pub regions: Vec<TargetRegion>,
    pub stats: TargetStats,
    /// target 段拆解计时（CLI 门控 banner 消费，不落产物）。
    pub timings: TargetTimings,
    /// 被 purge 的等位/冗余片段及候选杂合位点（用于单独输出）。
    pub purge: PurgeResult,
    /// 无参考同源的救援候选 primary（单独 FASTA/GFF 输出）。
    pub novel: Vec<NovelPlacement>,
    /// 与 primary 同 locus 的 alt 候选（单独输出，不进入主 novel 集合）。
    pub novel_alt: Vec<NovelPlacement>,
    /// novel primary/alt 分组明细。
    pub novel_groups: Vec<NovelAlleleGroup>,
    /// `--dup-groups` 启用时的 gang 状态（region 数、成员集、堆回记账）。
    pub dup: Option<DupAnnotation>,
    /// G4 画布裁剪：本画布被裁的基因（`--pan-prune`）。manifest 逐条如实出
    /// `status=unevaluated`（≠missing：未评估，非无证据）；空 = G3 前逐字节。
    pub pruned_genes: Vec<Gene>,
}

// ---------------------------------------------------------------------------
// 参考 / GFF 读取
// ---------------------------------------------------------------------------

pub fn read_reference(path: &Path) -> Result<Vec<RefRecord>, CommonError> {
    let mut r = FastaReader::new(open_maybe_gz(path)?);
    let mut out = Vec::new();
    while let Some(rec) = r.next_record()? {
        out.push(RefRecord {
            accession: rec.accession,
            seq: rec.sequence.into_bytes(),
        });
    }
    Ok(out)
}

pub(crate) fn parse_attrs(s: &str) -> HashMap<String, String> {
    let mut m = HashMap::new();
    for part in s.split(';') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        if let Some((k, v)) = p.split_once('=') {
            m.insert(k.trim().to_string(), v.trim().trim_matches('"').to_string());
        } else {
            // GTF: key "value"
            let mut it = p.splitn(2, char::is_whitespace);
            if let (Some(k), Some(v)) = (it.next(), it.next()) {
                m.insert(k.trim().to_string(), v.trim().trim_matches('"').to_string());
            }
        }
    }
    m
}

/// 解析 GFF3/GTF：优先 gene，其次 mRNA/transcript，最后 CDS。
pub fn parse_gff(path: &Path) -> Result<Vec<Gene>, CommonError> {
    let mut text = String::new();
    {
        use std::io::Read;
        let mut r = open_maybe_gz(path)?;
        r.read_to_string(&mut text)?;
    }
    let mut by_type: HashMap<String, Vec<Gene>> = HashMap::new();
    for (ln, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            return Err(CommonError::Param(format!("GFF 第{}行字段不足 9 列", ln + 1)));
        }
        let ty = f[2];
        if !matches!(ty, "gene" | "mRNA" | "transcript" | "CDS") {
            continue;
        }
        let start1: i64 = f[3]
            .parse()
            .map_err(|_| CommonError::Param(format!("GFF 第{}行 start 非整数", ln + 1)))?;
        if start1 <= 0 {
            return Err(CommonError::Param(format!("GFF 第{}行 start 必须 ≥1", ln + 1)));
        }
        let start = start1 - 1;
        let end: i64 = f[4]
            .parse()
            .map_err(|_| CommonError::Param(format!("GFF 第{}行 end 非整数", ln + 1)))?;
        if end <= start {
            return Err(CommonError::Param(format!("GFF 第{}行 end <= start", ln + 1)));
        }
        let attrs = parse_attrs(f[8]);
        let name = attrs
            .get("Name")
            .or_else(|| attrs.get("gene_name"))
            .or_else(|| attrs.get("gene"))
            .or_else(|| attrs.get("ID"))
            .or_else(|| attrs.get("gene_id"))
            .cloned()
            .unwrap_or_else(|| format!("{}_{}_{}", f[0], start + 1, end));
        let strand = f[6].chars().next().unwrap_or('.');
        let g = Gene {
            seqid: f[0].to_string(),
            start,
            end,
            name: name.replace(char::is_whitespace, "_"),
            strand,
        };
        by_type.entry(ty.to_string()).or_default().push(g);
    }
    for ty in ["gene", "mRNA", "transcript", "CDS"] {
        if let Some(v) = by_type.remove(ty) {
            let mut genes = v;
            genes.sort_by(|a, b| {
                a.seqid
                    .cmp(&b.seqid)
                    .then(a.start.cmp(&b.start))
                    .then(a.end.cmp(&b.end))
            });
            genes.dedup_by(|a, b| {
                a.seqid == b.seqid && a.start == b.start && a.end == b.end && a.name == b.name
            });
            return Ok(genes);
        }
    }
    Err(CommonError::Param(
        "GFF 中没有 gene/mRNA/transcript/CDS 特征".into(),
    ))
}

/// 每个基因的注释块（外显子 / CDS，绝对参考坐标，升序）。
/// `exons` 无 exon 行时存 CDS 块；`cds` 供 xspecies 的 ORF 门使用（可空）。
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GeneParts {
    pub exons: Vec<(i64, i64)>,
    pub cds: Vec<(i64, i64)>,
}

/// 解析 GFF3/GTF 的每基因外显子/CDS 块（xspecies 逐外显子投影 + ORF 门用）。
/// 多转录本按 (CDS 总长, 外显子总长) 取最长者；同分按转录本 ID 稳定选取。
pub fn parse_gene_parts(path: &Path) -> Result<HashMap<String, GeneParts>, CommonError> {
    use std::io::Read;
    let mut text = String::new();
    open_maybe_gz(path)?.read_to_string(&mut text)?;
    let name_of = |attrs: &HashMap<String, String>| -> Option<String> {
        attrs
            .get("Name")
            .or_else(|| attrs.get("gene_name"))
            .or_else(|| attrs.get("gene"))
            .or_else(|| attrs.get("ID"))
            .or_else(|| attrs.get("gene_id"))
            .cloned()
            .map(|s| s.replace(char::is_whitespace, "_"))
    };
    // 第一遍：gene 行（ID/gene_id → 解析后的基因名）与 mRNA/transcript 行（tx → 父基因 ID）
    let mut gene_name: HashMap<String, String> = HashMap::new();
    let mut tx_parent: Vec<(String, String)> = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let ty = f[2];
        if ty != "gene" && ty != "mRNA" && ty != "transcript" {
            continue;
        }
        let attrs = parse_attrs(f[8]);
        if ty == "gene" {
            let id = attrs
                .get("ID")
                .or_else(|| attrs.get("gene_id"))
                .cloned()
                .unwrap_or_default();
            if !id.is_empty() {
                let nm = name_of(&attrs).unwrap_or_else(|| id.clone());
                gene_name.insert(id.clone(), nm.clone());
                if let Some(gid) = attrs.get("gene_id") {
                    gene_name.entry(gid.clone()).or_insert(nm);
                }
            }
        } else {
            let tid = attrs
                .get("ID")
                .or_else(|| attrs.get("transcript_id"))
                .cloned();
            let par = attrs
                .get("Parent")
                .or_else(|| attrs.get("gene_id"))
                .cloned();
            if let (Some(t), Some(p)) = (tid, par) {
                tx_parent.push((t, p));
            }
        }
    }
    let mut tx_gene: HashMap<String, String> = HashMap::new();
    for (t, p) in tx_parent {
        let g = gene_name.get(&p).cloned().unwrap_or(p);
        tx_gene.insert(t, g);
    }
    #[derive(Default)]
    struct Tmp {
        exons: Vec<(i64, i64)>,
        cds: Vec<(i64, i64)>,
    }
    // 第二遍：exon / CDS 行 → 归属到 (基因名, 转录本 ID)
    let mut by_tx: HashMap<(String, String), Tmp> = HashMap::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || (f[2] != "exon" && f[2] != "CDS") {
            continue;
        }
        let start1: i64 = f[3].parse().unwrap_or(0);
        let end: i64 = f[4].parse().unwrap_or(0);
        if start1 <= 0 || end < start1 {
            continue;
        }
        let (start, end) = (start1 - 1, end.max(start1));
        let attrs = parse_attrs(f[8]);
        let tid = attrs
            .get("Parent")
            .or_else(|| attrs.get("transcript_id"))
            .cloned()
            .unwrap_or_default();
        let gene = if let Some(g) = tx_gene.get(&tid) {
            g.clone()
        } else if let Some(gid) = attrs.get("gene_id") {
            gene_name.get(gid).cloned().unwrap_or_else(|| gid.clone())
        } else if let Some(par) = attrs.get("Parent") {
            gene_name.get(par).cloned().unwrap_or_else(|| par.clone())
        } else {
            continue;
        };
        let e = by_tx.entry((gene, tid)).or_default();
        if f[2] == "exon" {
            e.exons.push((start, end));
        } else {
            e.cds.push((start, end));
        }
    }
    let mut grouped: HashMap<String, Vec<(String, Tmp)>> = HashMap::new();
    for ((gene, tid), tp) in by_tx {
        grouped.entry(gene).or_default().push((tid, tp));
    }
    let mut out: HashMap<String, GeneParts> = HashMap::new();
    for (gene, mut list) in grouped {
        list.sort_by(|a, b| a.0.cmp(&b.0));
        let mut best = 0usize;
        let mut best_key = (0u64, 0u64);
        for (i, (_, tp)) in list.iter().enumerate() {
            let cds_len: u64 = tp.cds.iter().map(|&(s, e)| (e - s).max(0) as u64).sum();
            let ex_len: u64 = tp.exons.iter().map(|&(s, e)| (e - s).max(0) as u64).sum();
            if i == 0 || (cds_len, ex_len) > best_key {
                best = i;
                best_key = (cds_len, ex_len);
            }
        }
        let tp = &list[best].1;
        let mut exons = tp.exons.clone();
        exons.sort_unstable();
        exons.dedup();
        let mut cds = tp.cds.clone();
        cds.sort_unstable();
        cds.dedup();
        if exons.is_empty() {
            exons = cds.clone();
        }
        if !exons.is_empty() {
            out.insert(gene, GeneParts { exons, cds });
        }
    }
    Ok(out)
}

/// GFF 基因 → 扩展 flank 并合并重叠区间。
pub fn build_regions(genes: &[Gene], refs: &[RefRecord], flank: i64) -> (Vec<RegionDef>, usize) {
    let mut idx_of: HashMap<&str, usize> = HashMap::new();
    for (i, r) in refs.iter().enumerate() {
        idx_of.insert(r.accession.as_str(), i);
    }
    let mut by_seq: Vec<Vec<Gene>> = vec![Vec::new(); refs.len()];
    let mut skipped = 0usize;
    for g in genes {
        match idx_of.get(g.seqid.as_str()) {
            Some(&i) => by_seq[i].push(g.clone()),
            None => skipped += 1,
        }
    }
    let mut out = Vec::new();
    for (i, list) in by_seq.into_iter().enumerate() {
        if list.is_empty() {
            continue;
        }
        let len = refs[i].seq.len() as i64;
        let mut list = list;
        list.sort_by_key(|g| (g.start, g.end));
        let mut cur: Option<RegionDef> = None;
        for g in list {
            let s = g.start.saturating_sub(flank).max(0);
            let e = g.end.saturating_add(flank).min(len);
            if e <= s {
                continue;
            }
            match &mut cur {
                Some(r) if s <= r.end => {
                    if e > r.end {
                        r.end = e;
                    }
                    r.genes.push(g);
                }
                _ => {
                    if let Some(r) = cur.take() {
                        out.push(r);
                    }
                    cur = Some(RegionDef {
                        seqid_idx: i,
                        start: s,
                        end: e,
                        genes: vec![g],
                    });
                }
            }
        }
        if let Some(r) = cur {
            out.push(r);
        }
    }
    out.sort_by_key(|r| (r.seqid_idx, r.start));
    (out, skipped)
}

// ---------------------------------------------------------------------------
// --dup-groups：gang 域合并与堆回（见 dupscan 模块动机说明）
// ---------------------------------------------------------------------------

/// gang 合并统计。
#[derive(Debug, Clone, Default)]
pub struct DupMergeStats {
    pub regions_in: usize,
    pub regions_out: usize,
    /// 至少有一个成员落进 region 的 gang 数
    pub groups_applied: usize,
    /// 为保持"域内序列唯一计数"而被吸进 gang 画布的非成员 region 数
    pub absorbed_regions: usize,
}

/// 堆回（gang_backfill）统计。
#[derive(Debug, Clone, Default)]
pub struct DupBackfillStats {
    /// 从兄弟成员借到碱基的基因数
    pub genes_filled: usize,
    pub filled_bp: u64,
    pub regions_touched: usize,
}

/// `--dup-groups` 的装配状态；索引全部按（合并后）region 序。
#[derive(Debug, Clone, Default)]
pub struct DupAnnotation {
    /// region idx → 涉及 gang id 列表（一般 1 个；链式连通时多个）
    pub gang_of_region: Vec<Vec<String>>,
    /// (region idx, 基因名)：该基因是本 gang 成员
    pub member: FxHashSet<(usize, String)>,
    /// (region idx, 基因名) → 基因体在 **region 局部坐标** 的 (lo, hi)；
    /// purge 同组豁免与相位标注共用（由 merge_gang_regions 填写）。
    pub member_slices: FxHashMap<(usize, String), (i64, i64)>,
    /// (region idx, 基因名) → 携带该成员 primary 摆放的 contig idx，即该
    /// 拷贝在伪基因组里所属的"单倍型集"；同 contig = 同一份共识来源
    /// （extract 在 purge 之后填写）。
    pub hap: FxHashMap<(usize, String), usize>,
    /// 样本 k-mer 覆盖峰 λ（由调用方设置；0 = 未知 → dosage 列输出 `-`）。
    pub lambda: f64,
    /// `dup_dosage` 填写：(region idx, 基因名) → 样本拷贝数估计（成员体上
    /// 保留摆放 cov_mean 的体覆盖均值 / λ；≈1 单拷贝，≈2 双拷贝塌缩…）。
    pub dosage: FxHashMap<(usize, String), f64>,
    /// purge 因同组豁免跳过的等位判定次数（summary 注入块里上报）。
    pub purge_exempt: usize,
    /// `gang_backfill` 填写：(region idx, 基因名) → 从兄弟成员复制的碱基数
    pub copied: FxHashMap<(usize, String), u64>,
    /// `xspecies_backfill` 填写（仅 pangenome 模式）：(region idx, 基因名) →
    /// 从同 pan-locus **其它物种**成员画布借来的碱基数。跨物种借来的碱基带分歧，
    /// manifest `dup_share=xspecies` 如实标注；种内堆回（`copied`）永远优先。
    pub xfilled: FxHashMap<(usize, String), u64>,
    /// `xspecies_backfill` 填过的 region 内坐标（region idx → 坐标表，写入序）。
    /// 供伪染色体写出（`write_pseudo`）把 xspecies 借来的碱基同步进 pseudo：
    /// 无 `--fill-gaps` / `--local-assemble` 时这是 `r.seq` 与 pseudo 的唯一
    /// 同步点；非 pan 跑法该表为空 → 伪染色体输出逐字节不变。
    pub xfill_pos: FxHashMap<usize, Vec<usize>>,
    pub merge: DupMergeStats,
    /// 组内成员在注释/参考里定位不到 region 的个数（名称不符或 seqid 不符）
    pub unresolved_members: usize,
    pub filled: DupBackfillStats,
    /// `xspecies_backfill` 汇总（仅 pangenome 模式会非零；summary 注入用）。
    pub xfill_stat: XBackfillStats,
}

/// `xspecies_backfill` 的每物种汇总。
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct XBackfillStats {
    pub genes_filled: usize,
    pub filled_bp: u64,
    pub regions_touched: usize,
}

/// gang 成员数 ≥2（同 region 内）或跨 region（需要合并画布）都算"应用"。
fn uf_find(uf: &mut [usize], i: usize) -> usize {
    let mut r = i;
    while uf[r] != r {
        uf[r] = uf[uf[r]];
        r = uf[r];
    }
    let mut c = i;
    while uf[c] != r {
        let n = uf[c];
        uf[c] = r;
        c = n;
    }
    r
}

#[allow(clippy::too_many_arguments)]
fn uf_union(
    uf: &mut [usize],
    gangs_at: &mut FxHashMap<usize, Vec<usize>>,
    members_at: &mut FxHashMap<usize, Vec<(usize, String)>>, // (group idx, member gene name)
    hosts_at: &mut FxHashMap<usize, Vec<usize>>,             // 放置过成员的 region
    a: usize,
    b: usize,
) {
    let (ra, rb) = (uf_find(uf, a), uf_find(uf, b));
    if ra == rb {
        return;
    }
    let (keep, lose) = if ra < rb { (ra, rb) } else { (rb, ra) };
    uf[lose] = keep;
    if let Some(v) = gangs_at.remove(&lose) {
        gangs_at.entry(keep).or_default().extend(v);
    }
    if let Some(v) = members_at.remove(&lose) {
        members_at.entry(keep).or_default().extend(v);
    }
    if let Some(v) = hosts_at.remove(&lose) {
        hosts_at.entry(keep).or_default().extend(v);
    }
}

/// 用 dupscan 分组把 gang 成员的 region 合并成凸包域（canvas 覆盖所有成员，
/// 参考坐标不变）。为维持 k-mer 全局唯一计数，与凸包相交的其它 region 一并
/// 吸进同域（其基因照常切片输出，`dup_share` 为 `-`）。
///
/// 要求 `regions` 按 (seqid_idx, start) 有序且同 seqid 内两两不相交
/// （`build_regions` 的既有不变量）——吸收扫描依赖这点做区间二分。
pub fn merge_gang_regions(
    regions: &[RegionDef],
    groups: &[crate::dupscan::DupGroup],
    refs: &[RefRecord],
) -> (Vec<RegionDef>, DupAnnotation) {
    let n = regions.len();
    // gene name → region idx（同名多 region 时按 group 声明的 seqid 消歧）
    let mut region_of_gene: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
    for (ri, r) in regions.iter().enumerate() {
        for g in &r.genes {
            region_of_gene.entry(g.name.as_str()).or_default().push(ri);
        }
    }
    // 每个 seqid 的 region 下标区间（regions 已按 (seqid_idx,start) 排序）
    let mut span: Vec<(usize, usize)> = vec![(0, 0); refs.len()];
    {
        let mut cur_sid = usize::MAX;
        let mut start = 0usize;
        for (ri, r) in regions.iter().enumerate() {
            if r.seqid_idx != cur_sid {
                if cur_sid != usize::MAX {
                    span[cur_sid] = (start, ri);
                }
                cur_sid = r.seqid_idx;
                start = ri;
            }
        }
        if cur_sid != usize::MAX {
            span[cur_sid] = (start, n);
        }
    }

    let mut uf: Vec<usize> = (0..n).collect();
    let mut gangs_at: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
    let mut members_at: FxHashMap<usize, Vec<(usize, String)>> = FxHashMap::default();
    let mut hosts_at: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
    let mut unresolved = 0usize;
    let mut groups_applied = 0usize;

    // 把 (group, member) 注解挂到 ri 的当前 root 上
    fn touch(
        uf: &mut [usize],
        gangs_at: &mut FxHashMap<usize, Vec<usize>>,
        members_at: &mut FxHashMap<usize, Vec<(usize, String)>>,
        hosts_at: &mut FxHashMap<usize, Vec<usize>>,
        ri: usize,
        gi: usize,
        name: &str,
    ) {
        let root = uf_find(uf, ri);
        let gset = gangs_at.entry(root).or_default();
        if !gset.contains(&gi) {
            gset.push(gi);
        }
        members_at.entry(root).or_default().push((gi, name.to_string()));
        let hset = hosts_at.entry(root).or_default();
        if !hset.contains(&ri) {
            hset.push(ri);
        }
    }

    for (gi, g) in groups.iter().enumerate() {
        let want = match refs.iter().position(|r| r.accession == g.seqid) {
            Some(i) => i,
            None => {
                unresolved += g.members.len();
                continue;
            }
        };
        let mut hosts: Vec<usize> = Vec::new();
        for m in &g.members {
            let found = region_of_gene
                .get(m.as_str())
                .and_then(|v| v.iter().find(|&&ri| regions[ri].seqid_idx == want))
                .copied();
            match found {
                Some(ri) => {
                    touch(&mut uf, &mut gangs_at, &mut members_at, &mut hosts_at, ri, gi, m);
                    if !hosts.contains(&ri) {
                        hosts.push(ri);
                    }
                }
                None => unresolved += 1,
            }
        }
        if hosts.is_empty() {
            continue;
        }
        // 同组所有 host region 连通：touch 时注解可能落在中间状态的 root 上，
        // 以连通后的最终 root 为准（uf_union 负责迁移三个 map 的条目）。
        let mut base = uf_find(&mut uf, hosts[0]);
        for &ri in &hosts[1..] {
            let rr = uf_find(&mut uf, ri);
            uf_union(&mut uf, &mut gangs_at, &mut members_at, &mut hosts_at, base, rr);
            base = uf_find(&mut uf, base);
        }
        groups_applied += 1;
    }

    // ---- 吸收迭代：凸包内其它 region 必须同画布，否则其 k-mer 被双份计数 ----
    loop {
        let mut changed = false;
        // 分量凸包
        let mut hulls: FxHashMap<usize, (usize, i64, i64)> = FxHashMap::default();
        for (ri, r) in regions.iter().enumerate() {
            let root = uf_find(&mut uf, ri);
            if !gangs_at.contains_key(&root) {
                continue;
            }
            let e = hulls
                .entry(root)
                .or_insert((r.seqid_idx, r.start, r.end));
            e.1 = e.1.min(r.start);
            e.2 = e.2.max(r.end);
        }
        for (root, (sid, lo, hi)) in hulls {
            let (a, b) = span[sid];
            // regions 按 (seqid_idx,start) 有序且同 seqid 内互不相交 →
            // 线性扫本 seqid 区间即可，相交者吸入分量（凸包随之扩大，下轮再扫）
            for (off, r) in regions[a..b].iter().enumerate() {
                let ri = a + off;
                if r.start >= hi {
                    break;
                }
                if r.end <= lo {
                    continue;
                }
                let rr = uf_find(&mut uf, ri);
                if rr != root {
                    uf_union(&mut uf, &mut gangs_at, &mut members_at, &mut hosts_at, root, rr);
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }

    // ---- 发射：分量 → 凸包 RegionDef；保持 (seqid_idx,start) 全序 ----
    let mut comps: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
    for ri in 0..n {
        comps.entry(uf_find(&mut uf, ri)).or_default().push(ri);
    }
    let mut merged: Vec<(RegionDef, Vec<String>, Vec<String>)> = Vec::new(); // (def, gangs, members)
    let mut absorbed = 0usize;
    let mut roots: Vec<usize> = comps.keys().copied().collect();
    roots.sort_unstable();
    for root in roots {
        let mut idxs = comps.remove(&root).unwrap();
        idxs.sort_unstable();
        let gangs: Vec<String> = match gangs_at.get(&root) {
            Some(set) => {
                let mut v: Vec<usize> = set.clone();
                v.sort_unstable();
                v.dedup();
                v.into_iter().map(|gi| format!("g{}", groups[gi].id)).collect()
            }
            None => Vec::new(),
        };
        let member_names: Vec<String> = match members_at.get(&root) {
            Some(set) => {
                let mut v: Vec<String> = set.iter().map(|(_, m)| m.clone()).collect();
                v.sort();
                v.dedup();
                v
            }
            None => Vec::new(),
        };
        if idxs.len() == 1 {
            let ri = idxs[0];
            merged.push((regions[ri].clone(), gangs, member_names));
            continue;
        }
        let sid = regions[idxs[0]].seqid_idx;
        let lo = idxs.iter().map(|&i| regions[i].start).min().unwrap();
        let hi = idxs.iter().map(|&i| regions[i].end).max().unwrap();
        let hosts = hosts_at.get(&root).cloned().unwrap_or_default();
        absorbed += idxs.iter().filter(|&&i| !hosts.contains(&i)).count();
        let mut gs: Vec<Gene> = idxs.iter().flat_map(|&i| regions[i].genes.clone()).collect();
        gs.sort_by(|a, b| (&a.name, a.start, a.end).cmp(&(&b.name, b.start, b.end)));
        merged.push((
            RegionDef {
                seqid_idx: sid,
                start: lo,
                end: hi,
                genes: gs,
            },
            gangs,
            member_names,
        ));
    }
    merged.sort_by_key(|r| (r.0.seqid_idx, r.0.start));

    let mut out: Vec<RegionDef> = Vec::with_capacity(merged.len());
    let mut ann = DupAnnotation {
        gang_of_region: Vec::with_capacity(merged.len()),
        ..Default::default()
    };
    ann.unresolved_members = unresolved;
    ann.merge = DupMergeStats {
        regions_in: n,
        regions_out: merged.len(),
        groups_applied,
        absorbed_regions: absorbed,
    };
    for (ni, (def, gangs, member_names)) in merged.into_iter().enumerate() {
        let mset: FxHashSet<&str> = member_names.iter().map(String::as_str).collect();
        for g in &def.genes {
            if mset.contains(g.name.as_str()) {
                ann.member.insert((ni, g.name.clone()));
                // 基因体 → region 局部坐标（凸包域内必定相交，钳位是保险）
                let lo = (g.start - def.start).max(0);
                let hi = (g.end - def.start).max(lo);
                ann.member_slices.insert((ni, g.name.clone()), (lo, hi));
            }
        }
        out.push(def);
        ann.gang_of_region.push(gangs);
    }
    (out, ann)
}

/// 堆回（pile-back）：画布投影 / gapfill / local-asm 全部结束后调用。把覆盖
/// 最足成员（proxy）基因体的共识序列按 **5' 锚定**平移、**只填 N** 地复制给
/// 覆盖不足的兄弟成员——不重比对，拷贝间 indel 造成的错位会停在 N，manifest
/// `dup_share=shared` 如实标记该基因含共享共识。
///
/// 直接证据（contig 投影、reads 补洞、局部组装）永远优先于借来的碱基。
pub fn gang_backfill(res: &mut TargetResult) -> DupBackfillStats {
    let TargetResult { regions, dup, stats, .. } = res;
    let Some(ann) = dup.as_mut() else {
        return DupBackfillStats::default();
    };
    let mut st = DupBackfillStats::default();
    for (ri, r) in regions.iter_mut().enumerate() {
        if ann.gang_of_region.get(ri).is_none_or(Vec::is_empty) {
            continue;
        }
        let members: Vec<&Gene> = r
            .def
            .genes
            .iter()
            .filter(|g| ann.member.contains(&(ri, g.name.clone())))
            .collect();
        if members.len() < 2 {
            continue;
        }
        let origin = r.def.start;
        let len = r.seq.len();
        let cov_of = |g: &Gene| -> usize {
            let a = (g.start - origin).max(0).min(len as i64) as usize;
            let b = (g.end - origin).max(0).min(len as i64) as usize;
            r.seq[a..b].iter().filter(|&&c| c != b'N').count()
        };
        let covs: Vec<usize> = members.iter().map(|g| cov_of(g)).collect();
        // proxy：覆盖最多的成员（并列取坐标最小，保证确定性）
        let mut best = 0usize;
        for i in 1..members.len() {
            if covs[i] > covs[best] {
                best = i;
            }
        }
        let s = members[best];
        let pbody = (s.end - s.start).max(1) as usize;
        if covs[best] < 100.max(pbody / 2) {
            continue; // 全组都没抽到足够东西：堆回没有依据
        }
        // minus 基因的 5' 端第一个碱基位于 end-1（end 为开区间右界）
        let coord = |five: i64, strand: char, k: i64| -> i64 {
            if strand == '-' {
                five - 1 - k
            } else {
                five + k
            }
        };
        let s5 = if s.strand == '-' { s.end } else { s.start };
        let mut touched = 0usize;
        for (i, t) in members.iter().enumerate() {
            if i == best {
                continue;
            }
            let t5 = if t.strand == '-' { t.end } else { t.start };
            let blen = (t.end - t.start).max(0) as usize;
            let mut dsts: Vec<(usize, u8)> = Vec::new();
            // 截到 proxy 体长：更远的 k 没有对应的近似位点
            for k in 0..blen.min(pbody) {
                let p_src = coord(s5, s.strand, k as i64);
                let p_dst = coord(t5, t.strand, k as i64);
                let (a, b) = (p_src - origin, p_dst - origin);
                if a < 0 || b < 0 || a as usize >= len || b as usize >= len {
                    continue;
                }
                let base = r.seq[a as usize];
                if base == b'N' || r.seq[b as usize] != b'N' {
                    continue; // 无共识可借 / 该位已有直接证据
                }
                dsts.push((b as usize, base));
            }
            let copied = dsts.len() as u64;
            for (d, base) in dsts {
                r.seq[d] = base;
            }
            if copied > 0 {
                ann.copied.insert((ri, t.name.clone()), copied);
                st.genes_filled += 1;
                st.filled_bp += copied;
                touched += 1;
            }
        }
        if touched > 0 {
            r.covered = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
            st.regions_touched += 1;
        }
    }
    ann.filled = st.clone();
    stats.covered_bp = regions.iter().map(|r| r.covered).sum();
    st
}

/// xspecies 供体→受体的位点映射（区域局部坐标）：只取受体为 N、供体非 N 的位点。
/// 供受体注释同链且外显子块数相同 → 按转录 5'→3' 配对、**每块独立 5' 锚定**
/// 平移（块间重置，避免不同参考注释内含子长度差累计错位）；否则退回旧版整
/// 基因体 5' 线性平移。返回 (受体 region 内坐标, 供体碱基)。
#[allow(clippy::too_many_arguments)]
fn xspecies_map_gene(
    dseq: &[u8],
    d_org: i64,
    dg: &Gene,
    dblocks: Option<&[(i64, i64)]>,
    tseq: &[u8],
    t_org: i64,
    rg: &Gene,
    tblocks: Option<&[(i64, i64)]>,
) -> Vec<(usize, u8)> {
    let (d_len, t_len) = (dseq.len(), tseq.len());
    let coord = |five: i64, strand: char, k: i64| -> i64 {
        if strand == '-' {
            five - 1 - k
        } else {
            five + k
        }
    };
    let mut out: Vec<(usize, u8)> = Vec::new();
    let exon_aware = dg.strand == rg.strand
        && dblocks.is_some_and(|b| !b.is_empty())
        && tblocks.is_some_and(|b| !b.is_empty())
        && dblocks.map(|b| b.len()) == tblocks.map(|b| b.len());
    if exon_aware {
        let db = dblocks.unwrap();
        let tb = tblocks.unwrap();
        // db/tb 均升序；'-' 链按转录 5'→3' 逆序配对
        let mut order: Vec<usize> = (0..db.len()).collect();
        if dg.strand == '-' {
            order.reverse();
        }
        for &k in &order {
            let (ds, de) = db[k];
            let (ts, te) = tb[k];
            let n = (de - ds).max(0).min((te - ts).max(0));
            for j in 0..n {
                let src = coord(if dg.strand == '-' { de } else { ds }, dg.strand, j) - d_org;
                let dst = coord(if rg.strand == '-' { te } else { ts }, rg.strand, j) - t_org;
                if src < 0 || dst < 0 || src as usize >= d_len || dst as usize >= t_len {
                    continue;
                }
                let base = dseq[src as usize];
                if base == b'N' || tseq[dst as usize] != b'N' {
                    continue;
                }
                out.push((dst as usize, base));
            }
        }
        // 内含子块：转录序相邻外显子对 → 基因组内含子区间；5' 半段按 5' 端
        // 锚定、3' 半段按 3' 端锚定（两端 spliced dinucleotide 对齐；长度差
        // 时中点切换，避免堆叠冲突），只填 N。
        for w in 0..order.len().saturating_sub(1) {
            let (a, b) = (order[w], order[w + 1]);
            let dlo = db[a].1.min(db[b].1);
            let dhi = db[a].0.max(db[b].0);
            let tlo = tb[a].1.min(tb[b].1);
            let thi = tb[a].0.max(tb[b].0);
            let (dl, tl) = (dhi - dlo, thi - tlo);
            if dl <= 0 || tl <= 0 {
                continue;
            }
            for j in 0..tl {
                let k_opt = if j < tl / 2 {
                    (j < dl).then_some(j)
                } else {
                    let from_end = tl - 1 - j;
                    (from_end < dl).then_some(dl - 1 - from_end)
                };
                let Some(k) = k_opt else { continue };
                let src = coord(if dg.strand == '-' { dhi } else { dlo }, dg.strand, k) - d_org;
                let dst = coord(if rg.strand == '-' { thi } else { tlo }, rg.strand, j) - t_org;
                if src < 0 || dst < 0 || src as usize >= d_len || dst as usize >= t_len {
                    continue;
                }
                let base = dseq[src as usize];
                if base == b'N' || tseq[dst as usize] != b'N' {
                    continue;
                }
                out.push((dst as usize, base));
            }
        }
        return out;
    }
    let d5 = if dg.strand == '-' { dg.end } else { dg.start };
    let t5 = if rg.strand == '-' { rg.end } else { rg.start };
    let pbody = (dg.end - dg.start).max(1) as usize;
    let blen = (rg.end - rg.start).max(0) as usize;
    for k in 0..blen.min(pbody) {
        let src = coord(d5, dg.strand, k as i64) - d_org;
        let dst = coord(t5, rg.strand, k as i64) - t_org;
        if src < 0 || dst < 0 || src as usize >= d_len || dst as usize >= t_len {
            continue;
        }
        let base = dseq[src as usize];
        if base == b'N' || tseq[dst as usize] != b'N' {
            continue;
        }
        out.push((dst as usize, base));
    }
    out
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OrfClass {
    Intact,
    NoStop,
    NoStart,
    HasN,
    Not3,
    InternalStop,
}

fn is_stop_codon(c: &[u8]) -> bool {
    if c.len() < 3 {
        return false;
    }
    let b = [
        c[0].to_ascii_uppercase(),
        c[1].to_ascii_uppercase(),
        c[2].to_ascii_uppercase(),
    ];
    matches!(&b, b"TAA" | b"TAG" | b"TGA")
}

fn orf_class(cds: &[u8]) -> (OrfClass, usize) {
    let n = cds
        .iter()
        .filter(|&&b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        .count();
    if n > 0 {
        return (OrfClass::HasN, n);
    }
    if !cds.len().is_multiple_of(3) {
        return (OrfClass::Not3, 0);
    }
    let mut internal = 0usize;
    if cds.len() >= 6 {
        for i in (3..cds.len() - 3).step_by(3) {
            if is_stop_codon(&cds[i..i + 3]) {
                internal += 1;
            }
        }
    }
    if internal > 0 {
        return (OrfClass::InternalStop, internal);
    }
    let start = cds.len() >= 3 && cds[..3].eq_ignore_ascii_case(b"ATG");
    let tail = cds.len() >= 3 && is_stop_codon(&cds[cds.len() - 3..]);
    if !start {
        return (OrfClass::NoStart, 0);
    }
    if !tail {
        return (OrfClass::NoStop, 0);
    }
    (OrfClass::Intact, 0)
}

fn orf_rank(c: OrfClass) -> i32 {
    match c {
        OrfClass::Intact => 5,
        OrfClass::NoStop => 4,
        OrfClass::NoStart => 3,
        OrfClass::HasN => 2,
        OrfClass::Not3 => 1,
        OrfClass::InternalStop => 0,
    }
}

/// 找出被候选填充新变成终止密码子的 CDS 密码子，把其对应的 region 坐标加入
/// `drop`（即使填充后仍残留 N 也要检出；只比较被改动密码子，避免误杀受体原本
/// 就有的终止/差异）。调用方把这些坐标从候选填充中剔除（宁留 N）。
fn mask_new_stop_codons(
    before: &[u8],
    after: &[u8],
    cds_pos: &[usize],
    drop: &mut FxHashSet<usize>,
) {
    if before.len() != after.len() || after.len() < 6 {
        return;
    }
    for i in (3..after.len() - 3).step_by(3) {
        if is_stop_codon(&after[i..i + 3]) && before[i..i + 3] != after[i..i + 3] {
            for j in i..i + 3 {
                if let Some(&p) = cds_pos.get(j) {
                    drop.insert(p);
                }
            }
        }
    }
}

/// 按 `region_cds_seq` 的碱基顺序给出每个 CDS 碱基对应的 region 内坐标。
fn cds_region_positions(
    origin: i64,
    len: usize,
    blocks: &[(i64, i64)],
    strand: char,
) -> Vec<usize> {
    let mut sorted = blocks.to_vec();
    sorted.sort_unstable();
    let mut v: Vec<usize> = Vec::new();
    for (s, e) in sorted {
        let a = (s - origin).max(0).min(len as i64) as usize;
        let b = (e - origin).max(0).min(len as i64) as usize;
        v.extend(a..b);
    }
    if strand == '-' {
        v.reverse();
    }
    v
}

/// 从 region 共识 + 候选覆盖碱基按 CDS 块（升序基因组坐标）拼出转录方向 CDS。
fn region_cds_seq(
    r: &TargetRegion,
    blocks: &[(i64, i64)],
    strand: char,
    overrides: Option<&FxHashMap<usize, u8>>,
) -> Vec<u8> {
    let origin = r.def.start;
    let mut sorted: Vec<(i64, i64)> = blocks.to_vec();
    sorted.sort_unstable();
    let mut seq: Vec<u8> = Vec::new();
    for (s, e) in sorted {
        let a = (s - origin).max(0).min(r.seq.len() as i64) as usize;
        let b = (e - origin).max(0).min(r.seq.len() as i64) as usize;
        for idx in a..b {
            let base = overrides
                .and_then(|m| m.get(&idx).copied())
                .unwrap_or(r.seq[idx]);
            seq.push(base.to_ascii_uppercase());
        }
    }
    if strand == '-' {
        revcomp_seq(&seq)
    } else {
        seq
    }
}

/// 跨物种堆回（pangenome 模式第三段回填，见 assembly --species）：某成员在本
/// 物种画布上覆盖不足（< max(100, 体长/2)，即种内堆回也没能救回来）时，在同
/// pan-locus 的**其它物种**成员里选供体，按其 5' 锚定、strand-aware 地平移，
/// 把画布碱基 **只填 N** 地移植进本成员画布。借来的碱基带物种间分歧——
/// manifest `dup_share=xspecies` 显式标注，绝不冒充直接证据。
///
/// 供体选择不只看覆盖：若两端注释均有外显子/CDS 块，按**逐外显子**投影
/// （块间独立重置，消除内含子长度差累计错位），内含子块按 5' / 3' 两端各
/// 锚定一半（对齐 splice 位点）；并以受体 CDS 的 ORF 质量（`orf_class`）
/// 择优，ORF 门把会新引入内部终止的 CDS 密码子掩掉（宁留 N，其余位点仍可
/// 借入）。受体触发条件为低覆盖（cov < max(100, 体长/2)）或 CDS 仍含 N。
/// 无注释块信息或外显子数不等时退回旧版整基因体 5' 线性平移。
///
/// `loci` 为按 locus 数字序、成员按 (物种索引, 基因名) 全序的分组（用
/// `panloci::group_for_backfill` 构造，保证确定性）；基因名在某物种定位不到
/// 时跳过不报错（注释版本差异容忍）。返回按物种的堆回统计。
pub fn xspecies_backfill(
    targets: &mut [TargetResult],
    loci: &[(String, Vec<(usize, String)>)],
) -> Vec<XBackfillStats> {
    xspecies_backfill_with_parts(targets, loci, &[])
}

/// `xspecies_backfill` 的带注释块版本（`gene_parts[sp]` = 该画布的
/// gene name → 外显子/CDS 块；空表/缺项 = 该基因退回旧线性映射）。
pub fn xspecies_backfill_with_parts(
    targets: &mut [TargetResult],
    loci: &[(String, Vec<(usize, String)>)],
    gene_parts: &[HashMap<String, GeneParts>],
) -> Vec<XBackfillStats> {
    let mut sts = vec![XBackfillStats::default(); targets.len()];
    let mut touched_sp = vec![false; targets.len()];
    // 基因名 → (region, region 内序)：首个出现为准（build_regions 保同名唯一）
    let mut idx: Vec<FxHashMap<String, (usize, usize)>> = Vec::with_capacity(targets.len());
    for t in targets.iter() {
        let mut m: FxHashMap<String, (usize, usize)> = FxHashMap::default();
        for (ri, r) in t.regions.iter().enumerate() {
            for (gi, g) in r.def.genes.iter().enumerate() {
                m.entry(g.name.clone()).or_insert((ri, gi));
            }
        }
        idx.push(m);
    }
    let cov_of = |r: &TargetRegion, g: &Gene| -> usize {
        let len = r.seq.len();
        let a = (g.start - r.def.start).max(0).min(len as i64) as usize;
        let b = (g.end - r.def.start).max(0).min(len as i64) as usize;
        r.seq[a..b].iter().filter(|&&c| c != b'N').count()
    };
    for (lid, members) in loci {
        // 本 locus 全部成员的当前状态（先读后写：donor 集与 receiver 集互斥，
        // 单趟顺序即确定）
        let mut es: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
        for (sp, gene) in members {
            let Some(&(ri, gi)) = idx.get(*sp).and_then(|m| m.get(gene.as_str())) else {
                continue;
            };
            let r = &targets[*sp].regions[ri];
            let g = &r.def.genes[gi];
            es.push((*sp, ri, gi, cov_of(r, g), (g.end - g.start).max(1) as usize));
        }
        if es.len() < 2 {
            continue;
        }
        for ei in 0..es.len() {
            let (sp, ri, gi, cov, body) = es[ei];
            if cov >= body {
                continue; // 基因体已无 N：无可借位点
            }
            // 受体基因的注释块与当前 ORF 状态（无 CDS 注释时退回旧行为）
            let (rname, rstrand, rblocks, rcds, before_orf, before_cds, cds_pos) = {
                let rt = &targets[sp].regions[ri];
                let rg = &rt.def.genes[gi];
                let rp = gene_parts.get(sp).and_then(|m| m.get(rg.name.as_str()));
                let rblocks: Option<Vec<(i64, i64)>> = rp.and_then(|p| {
                    let b = if p.exons.is_empty() { &p.cds } else { &p.exons };
                    if b.is_empty() {
                        None
                    } else {
                        Some(b.clone())
                    }
                });
                let rcds: Option<Vec<(i64, i64)>> = rp.and_then(|p| {
                    if p.cds.is_empty() {
                        None
                    } else {
                        Some(p.cds.clone())
                    }
                });
                let before_cds = rcds
                    .as_ref()
                    .map(|cds| region_cds_seq(rt, cds, rg.strand, None));
                let before = before_cds.as_ref().map(|seq| orf_class(seq));
                let cds_pos: Option<Vec<usize>> = rcds.as_ref().map(|cds| {
                    cds_region_positions(rt.def.start, rt.seq.len(), cds, rg.strand)
                });
                (
                    rg.name.clone(),
                    rg.strand,
                    rblocks,
                    rcds,
                    before,
                    before_cds,
                    cds_pos,
                )
            };
            // 旧阈值只服务低覆盖受体；若受体 CDS 仍含 N（hasN），即使基因体覆盖
            // ≥ 一半也尝试只填 N 借回缺失 CDS（ORF 门仍屏蔽新终止密码子，宁留 N）。
            let cds_has_n = matches!(before_orf, Some((OrfClass::HasN, _)));
            if cov >= 100.max(body / 2) && !cds_has_n {
                continue;
            }
            // 供体候选评估：逐供体算填充结果 + ORF 质量；ORF 门把会新引入内部
            // 终止密码子的 CDS 位点掩掉（宁留 N），其余位点仍可正常借入；同质量
            // 取覆盖最高、再按成员序。
            type PickKey = (i32, i32, i64);
            let mut best: Option<(PickKey, Vec<(usize, u8)>)> = None;
            for &(dsp, dri, dgi, dcov, dbody) in &es {
                if dsp == sp || dcov < 100.max(dbody / 2) {
                    continue;
                }
                let mut dsts = {
                    let dr = &targets[dsp].regions[dri];
                    let rt = &targets[sp].regions[ri];
                    let dg = &dr.def.genes[dgi];
                    let rg = &rt.def.genes[gi];
                    let dblocks = gene_parts
                        .get(dsp)
                        .and_then(|m| m.get(dg.name.as_str()))
                        .and_then(|p| {
                            let b = if p.exons.is_empty() { &p.cds } else { &p.exons };
                            if b.is_empty() {
                                None
                            } else {
                                Some(b.as_slice())
                            }
                        });
                    xspecies_map_gene(
                        dr.seq.as_slice(),
                        dr.def.start,
                        dg,
                        dblocks,
                        rt.seq.as_slice(),
                        rt.def.start,
                        rg,
                        rblocks.as_deref(),
                    )
                };
                if dsts.is_empty() {
                    continue;
                }
                let key: (i32, i32, i64) = match (
                    rcds.as_deref(),
                    before_orf.as_ref(),
                    before_cds.as_deref(),
                    cds_pos.as_deref(),
                ) {
                    (Some(cds), Some(_), Some(bseq), Some(cpos)) => {
                        let rt = &targets[sp].regions[ri];
                        let mut ov: FxHashMap<usize, u8> = dsts.iter().copied().collect();
                        let mut seq = region_cds_seq(rt, cds, rstrand, Some(&ov));
                        let mut drop: FxHashSet<usize> = FxHashSet::default();
                        mask_new_stop_codons(bseq, &seq, cpos, &mut drop);
                        if !drop.is_empty() {
                            dsts.retain(|(d, _)| !drop.contains(d));
                            if dsts.is_empty() {
                                continue;
                            }
                            ov = dsts.iter().copied().collect();
                            seq = region_cds_seq(rt, cds, rstrand, Some(&ov));
                        }
                        let (acls, an) = orf_class(&seq);
                        (1 + orf_rank(acls), -(an as i32), dcov as i64)
                    }
                    _ => (0, 0, dcov as i64),
                };
                let better = match &best {
                    None => true,
                    Some((bk, _)) => key > *bk,
                };
                if better {
                    best = Some((key, dsts));
                }
            }
            let Some((_, dsts)) = best else { continue };
            let copied = dsts.len() as u64;
            let xpos: Vec<usize> = dsts.iter().map(|&(d, _)| d).collect();
            {
                let rmut = &mut targets[sp].regions[ri];
                for &(d, base) in &dsts {
                    rmut.seq[d] = base;
                }
                rmut.covered = rmut.seq.iter().filter(|&&b| b != b'N').count() as u64;
            }
            let st = &mut sts[sp];
            st.genes_filled += 1;
            st.filled_bp += copied;
            st.regions_touched += 1;
            touched_sp[sp] = true;
            let nreg = targets[sp].regions.len();
            let ann = targets[sp].dup.get_or_insert_with(|| DupAnnotation {
                gang_of_region: vec![Vec::new(); nreg],
                ..DupAnnotation::default()
            });
            ann.xfilled.insert((ri, rname.clone()), copied);
            ann.xfill_pos.entry(ri).or_default().extend(xpos);
            ann.member.insert((ri, rname.clone()));
            let gangs = &mut ann.gang_of_region[ri];
            if !gangs.iter().any(|v| v == lid) {
                gangs.push(lid.clone());
            }
        }
    }
    for (sp, t) in targets.iter_mut().enumerate() {
        if touched_sp[sp] {
            t.stats.covered_bp = t.regions.iter().map(|r| r.covered).sum();
            if let Some(ann) = t.dup.as_mut() {
                ann.xfill_stat = sts[sp];
            }
        }
    }
    sts
}

/// (region, 基因名) → (dup_share 值, 成员体画布覆盖, 剂量)：与 manifest 行
/// 同一语义（shared > xspecies > none/direct；非成员 `-`），pan 总表复用。
pub fn dup_share_of(t: &TargetResult, ri: usize, gene: &str) -> (String, u64, Option<f64>) {
    let covered = match t.regions[ri].def.genes.iter().find(|g| g.name == gene) {
        Some(g) => {
            let r = &t.regions[ri];
            let len = r.seq.len();
            let a = (g.start - r.def.start).max(0).min(len as i64) as usize;
            let b = (g.end - r.def.start).max(0).min(len as i64) as usize;
            r.seq[a..b].iter().filter(|&&c| c != b'N').count() as u64
        }
        None => 0,
    };
    let Some(ann) = &t.dup else {
        return ("-".to_string(), covered, None);
    };
    let key = (ri, gene.to_string());
    let share = if ann.member.contains(&key) {
        match ann.copied.get(&key) {
            Some(&c) if c > 0 => "shared",
            _ => {
                if ann.xfilled.contains_key(&key) {
                    "xspecies"
                } else if covered == 0 {
                    "none"
                } else {
                    "direct"
                }
            }
        }
    } else {
        "-"
    };
    (share.to_string(), covered, ann.dosage.get(&key).copied())
}

/// gang 成员剂量估计：成员体上"保留摆放（post-purge primary）contig 的
/// k-mer 覆盖 cov_mean"按体覆盖加权求和，再除以样本 λ——与 λ 同单位，
/// 单拷贝双等位 ≈1（两条 ≈λ/2 的等位各自覆盖体），n 份拷贝塌缩 ≈n。
/// 在 extract（purge 之后）与 gapfill/local-asm（不加 placements）之间的
/// 任意时刻调用均可；λ 未设置则不填列。
pub fn dup_dosage(res: &mut TargetResult, contigs: &[Unitig]) {
    let Some(ann) = res.dup.as_ref() else {
        return;
    };
    let lam = ann.lambda;
    if lam <= 0.0 {
        return;
    }
    let mut rows: Vec<((usize, String), f64)> = Vec::new();
    for ((ri, name), &(lo, hi)) in &ann.member_slices {
        let Some(r) = res.regions.get(*ri) else {
            continue;
        };
        let body = (hi - lo).max(1) as f64;
        let mut sum = 0.0f64;
        for pl in &r.placements {
            // Orf 无参考坐标；Spliced 是多块分片投影，剂量口径混用会虚增——
            // 两条通道都只进摆放/共识，不进 dup 剂量列。
            if matches!(pl.source, PlacementSource::Orf | PlacementSource::Spliced) {
                continue;
            }
            let ov = (pl.start + pl.len as i64).min(hi) - pl.start.max(lo);
            if ov <= 0 {
                continue;
            }
            sum += contigs[pl.contig].cov_mean * ov as f64;
        }
        rows.push(((*ri, name.clone()), (sum / body / lam).clamp(0.0, 16.0)));
    }
    if let Some(ann) = res.dup.as_mut() {
        for (key, d) in rows {
            ann.dosage.insert(key, d);
        }
    }
}

// ---------------------------------------------------------------------------
// pan-graph-assist：坟场复活（延迟裁决执行层）
// ---------------------------------------------------------------------------

/// `--pan-graph-assist` 待复活候选：坟场账本下标 + 扩展 contig 下标。
#[derive(Debug, Clone, Copy)]
pub struct RescueItem {
    pub ledger_idx: usize,
    pub contig: usize,
}

/// 一条通过校验并回写的复活。
#[derive(Debug, Clone)]
pub struct RescueHit {
    pub ledger_idx: usize,
    pub contig: usize,
    pub region: usize,
    pub start: i64,
    pub flip: bool,
    pub anchors: usize,
    /// 本摆放实际填补的 N 碱基数（region.seq 内）。
    pub painted_bp: u64,
    /// 首个被改善（此前非 full、covered 增加）的基因名及其此前 status。
    pub gene: String,
    pub status_before: &'static str,
}

#[derive(Debug, Clone, Default)]
pub struct PanAssistMerge {
    /// `place_contig` 锚定命中数（含未通过"改善非 full 基因"校验者）
    pub anchored: usize,
    pub hits: Vec<RescueHit>,
    pub painted_bp: u64,
}

/// pan 辅助解图执行层（延迟裁决）：把坟场候选 contig 锚回**问题位点**。
///
/// 对 `problem_regions` 子集建 [`TargetIndex`]（与 DNA 主通道同一 `seed_k` /
/// `min_anchors` / 2× 支配规则），每个 `items` 候选调用 `place_contig`：命中
/// 即把 `TargetPlacement{source: PanRescue}` 追加进 `region.placements` 并用
/// `paint_placement` 只填 region 共识序列（`r.seq`）的 N 位（与 xspecies
/// 同"只填 N"语义；已有碱基不动）。回写前要求该摆放真实提高至少一个此前
/// 非 full 基因体的 covered（否则回滚、不登记）：复活只为位点存在性，不为
/// 填侧翼。`contigs` 必须对 `items[*].contig` 可达（调用方在扩展 contig
/// 表：原 contig 序 + 坟场账本序）。
pub fn panassist_merge(
    res: &mut TargetResult,
    refs: &[RefRecord],
    problem_regions: &[usize],
    items: &[RescueItem],
    contigs: &[Unitig],
    p: &TargetParams,
) -> PanAssistMerge {
    let mut out = PanAssistMerge::default();
    if problem_regions.is_empty() || items.is_empty() {
        return out;
    }
    let defs: Vec<RegionDef> = problem_regions
        .iter()
        .map(|&ri| res.regions[ri].def.clone())
        .collect();
    let idx = TargetIndex::build(refs, &defs, p.seed_k);
    // 逐基因覆盖（与 write_gene_manifest 同口径：clamp 到 region 长度）
    let gene_covers = |r: &TargetRegion| -> Vec<(u64, u64)> {
        r.def
            .genes
            .iter()
            .map(|g| {
                let a = (g.start - r.def.start).max(0).min(r.seq.len() as i64) as usize;
                let b = (g.end - r.def.start).max(0).min(r.seq.len() as i64) as usize;
                let cov = if b > a {
                    r.seq[a..b].iter().filter(|&&c| c != b'N').count() as u64
                } else {
                    0
                };
                (cov, (b - a).max(1) as u64)
            })
            .collect()
    };
    let mut newly_touched = 0usize;
    let mut touched_regions: FxHashSet<usize> = FxHashSet::default();
    for it in items {
        let Some(u) = contigs.get(it.contig) else {
            continue;
        };
        let Some((rl, start, flip, anchors)) = idx.place_contig(&u.seq, &defs, p) else {
            continue;
        };
        out.anchored += 1;
        let ri = problem_regions[rl];
        let r = &mut res.regions[ri];
        let before = gene_covers(r);
        let saved = r.seq.clone();
        let pl = TargetPlacement {
            qstart: 0,
            contig: it.contig,
            start,
            len: u.seq.len(),
            flip,
            anchors,
            source: PlacementSource::PanRescue,
        };
        let rlen = r.seq.len() as i64;
        paint_placement(&mut r.seq, 0, 0, rlen, &pl, u);
        let after = gene_covers(r);
        let mut improved: Option<(usize, &'static str)> = None;
        for (gi, &(cov_b, len)) in before.iter().enumerate() {
            let st = crate::panassist::manifest_status(cov_b, len);
            if st != "full" && after[gi].0 > cov_b {
                improved = Some((gi, st));
                break;
            }
        }
        let Some((gi, st)) = improved else {
            // 没填上位点基因体的 N → 回滚（不追加摆放、不计数）
            r.seq = saved;
            continue;
        };
        let new_cov = r.seq.iter().filter(|&&b| b != b'N').count() as u64;
        let painted = new_cov.saturating_sub(r.covered);
        let was_empty = r.placements.is_empty();
        r.covered = new_cov;
        let gene = r.def.genes[gi].name.clone();
        r.placements.push(pl);
        if was_empty {
            newly_touched += 1;
        }
        touched_regions.insert(ri);
        out.hits.push(RescueHit {
            ledger_idx: it.ledger_idx,
            contig: it.contig,
            region: ri,
            start,
            flip,
            anchors,
            painted_bp: painted,
            gene,
            status_before: st,
        });
        out.painted_bp += painted;
    }
    if !out.hits.is_empty() {
        res.stats.placements += out.hits.len();
        res.stats.covered_bp = res.regions.iter().map(|r| r.covered).sum();
        res.stats.regions_with_contigs += newly_touched;
        res.stats.missing_regions = res
            .stats
            .num_regions
            .saturating_sub(res.stats.regions_with_contigs);
        let new_contigs: FxHashSet<usize> = out.hits.iter().map(|h| h.contig).collect();
        res.stats.contigs_placed += new_contigs.len();
        res.stats.pan_rescue_placements += out.hits.len();
        res.stats.pan_rescue_bp += out.painted_bp;
        res.stats.pan_rescue_regions += touched_regions.len();
    }
    out
}

// ---------------------------------------------------------------------------
// 锚定索引
// ---------------------------------------------------------------------------

const ID_MASK: u64 = 0x7fff_ffff;
const POS_MASK: u64 = 0x7fff_ffff;

pub(crate) fn pack_loc(rid: u32, pos: u32, rev: bool) -> u64 {
    (rid as u64 & ID_MASK) | ((pos as u64 & POS_MASK) << 32) | ((rev as u64) << 63)
}

pub(crate) fn unpack_loc(v: u64) -> (u32, u32, bool) {
    (
        (v & ID_MASK) as u32,
        ((v >> 32) & POS_MASK) as u32,
        (v >> 63) != 0,
    )
}

#[derive(Default)]
struct TargetScratch {
    raw: Vec<(u64, i64)>,
    starts: Vec<i64>,
    clusters: Vec<(usize, usize, usize)>,
}

thread_local! {
    static TARGET_SCRATCH: RefCell<TargetScratch> =
        RefCell::new(TargetScratch::default());
}
thread_local! {
    static PIECE_SCRATCH: RefCell<Vec<(u64, i64, u32)>> = const { RefCell::new(Vec::new()) };
}

type PlacementPiece = (i64, usize, usize);
type PieceHit = (usize, i64, bool, usize, Vec<PlacementPiece>);

struct TargetIndex {
    k: usize,
    locs: UniqueIndex,
}

impl TargetIndex {
    fn build(refs: &[RefRecord], regions: &[RegionDef], k: usize) -> Self {
        let mut seqs: Vec<&[u8]> = Vec::with_capacity(regions.len());
        for r in regions.iter() {
            let seq = &refs[r.seqid_idx].seq;
            let s = r.start as usize;
            let e = (r.end as usize).min(seq.len());
            seqs.push(if e.saturating_sub(s) >= k {
                &seq[s..e]
            } else {
                &[]
            });
        }
        let locs = UniqueIndex::build(&seqs, k, |ri, pos, rev| {
            pack_loc(ri as u32, pos as u32, rev)
        });
        TargetIndex { k, locs }
    }

    /// contig → (region, 起点, 是否翻转, 锚点数)。
    fn place_contig(
        &self,
        contig: &[u8],
        regions: &[RegionDef],
        p: &TargetParams,
    ) -> Option<(usize, i64, bool, usize)> {
        let l = contig.len();
        let k = self.k;
        if l < k {
            return None;
        }
        TARGET_SCRATCH.with(|cell| {
            let mut sc = cell.borrow_mut();
            let TargetScratch {
                raw,
                starts,
                clusters,
            } = &mut *sc;
            raw.clear();
            // 平表收集 (key=(region<<1)|plus, start)，按键排序后分组；每组用
            // 可复用缓冲聚类。旧实现每个命中都做一次每 contig HashMap entry +
            // Vec 分配（真批总锚点 1.757 亿）。
            // 查询按 16 个 k-mer 一批：先对整批首选槽发硬件预取，再依次探测，
            // 软件流水隐藏 4GB 索引随机访问的 DRAM 延迟；产物顺序不变。
            const QBATCH: usize = 16;
            let mut batch: [(u64, u64, u32, bool); QBATCH] = [(0, 0, 0, false); QBATCH];
            let mut bn = 0usize;
            let mut flush = |batch: &[(u64, u64, u32, bool); QBATCH], bn: usize| {
                for &(_, h, _, _) in &batch[..bn] {
                    self.locs.prefetch_hashed(h);
                }
                for &(canon, h, off, read_rev) in &batch[..bn] {
                    let Some(packed) = self.locs.get_hashed(canon, h) else {
                        continue;
                    };
                    let (rid, pos, c_rev) = unpack_loc(packed);
                    let plus = read_rev == c_rev;
                    let off = off as usize;
                    let start = if plus {
                        pos as i64 - off as i64
                    } else {
                        pos as i64 - (l - k - off) as i64
                    };
                    raw.push(((u64::from(rid) << 1) | u64::from(plus), start));
                }
            };
            kmer::for_each_kmer_pos(contig, k, |off, canon, read_rev| {
                let h = UniqueIndex::hash_key(canon);
                batch[bn] = (canon, h, off as u32, read_rev);
                bn += 1;
                if bn == QBATCH {
                    flush(&batch, bn);
                    bn = 0;
                }
            });
            if bn > 0 {
                flush(&batch, bn);
            }
            if raw.is_empty() {
                return None;
            }
            raw.sort_unstable_by_key(|h| h.0);

            // 每组按坐标间隙聚类；取最佳簇，并要求 ≥2× 次佳（组内或组间）。
            // 固定按 key 升序 = (region, plus) 顺序评估：并列最佳时选 region
            // 序号小的，避免输入顺序导致不确定。
            let mut best: Option<(u32, bool, usize, i64)> = None;
            let mut competitor = 0usize;
            let mut i = 0usize;
            while i < raw.len() {
                let key = raw[i].0;
                starts.clear();
                while i < raw.len() && raw[i].0 == key {
                    starts.push(raw[i].1);
                    i += 1;
                }
                let rid = (key >> 1) as u32;
                let plus = key & 1 != 0;
                let (count, med, second) = if starts.len() == 1 {
                    (1usize, starts[0], 0usize)
                } else {
                    cluster_stats_in_place(starts, p.cluster_tol, clusters)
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
                        best = Some((rid, plus, count, med));
                    }
                }
            }
            let (rid, plus, count, med) = best?;
            if count < p.min_anchors || count < 2 * competitor {
                return None;
            }
            if rid as usize >= regions.len() {
                return None;
            }
            // 起点太离谱（contig 与 region 完全不相交）则丢弃
            let rlen = regions[rid as usize].end - regions[rid as usize].start;
            if med >= rlen || med + l as i64 <= 0 {
                return None;
            }
            Some((rid as usize, med, !plus, count))
        })
    }
    /// 与 `place_contig` 同判据，但保留 winning cluster 各锚点的投影 offset，
    /// 把 contig 在 indel 处拆成若干 colinear 块；每块返回
    /// `(region, 全局起点, flip, anchors, [(块 start, qstart, len)])`。
    fn place_contig_pieces(
        &self,
        contig: &[u8],
        regions: &[RegionDef],
        p: &TargetParams,
    ) -> Option<PieceHit> {
        let l = contig.len();
        let k = self.k;
        if l < k {
            return None;
        }
        PIECE_SCRATCH.with(|cell| {
            let mut raw = cell.borrow_mut();
            raw.clear();
            const QBATCH: usize = 16;
            let mut batch: [(u64, u64, u32, bool); QBATCH] = [(0, 0, 0, false); QBATCH];
            let mut bn = 0usize;
            let l_i64 = l as i64;
            let mut flush = |batch: &[(u64, u64, u32, bool); QBATCH], bn: usize| {
                for &(_, h, _, _) in &batch[..bn] {
                    self.locs.prefetch_hashed(h);
                }
                for &(canon, h, off, read_rev) in &batch[..bn] {
                    let Some(packed) = self.locs.get_hashed(canon, h) else {
                        continue;
                    };
                    let (rid, pos, c_rev) = unpack_loc(packed);
                    let plus = read_rev == c_rev;
                    let off = off as usize;
                    let offp = if plus { off } else { l - k - off };
                    let start = pos as i64 - offp as i64;
                    raw.push(((u64::from(rid) << 1) | u64::from(plus), start, offp as u32));
                }
            };
            kmer::for_each_kmer_pos(contig, k, |off, canon, read_rev| {
                let h = UniqueIndex::hash_key(canon);
                batch[bn] = (canon, h, off as u32, read_rev);
                bn += 1;
                if bn == QBATCH {
                    flush(&batch, bn);
                    bn = 0;
                }
            });
            if bn > 0 {
                flush(&batch, bn);
            }
            if raw.is_empty() {
                return None;
            }
            raw.sort_unstable_by_key(|&(key, start, _)| (key, start));
            let mut best: Option<(u32, bool, usize, i64, usize, usize)> = None;
            let mut competitor = 0usize;
            let mut i = 0usize;
            while i < raw.len() {
                let key = raw[i].0;
                let gs = i;
                while i < raw.len() && raw[i].0 == key {
                    i += 1;
                }
                let ge = i;
                let rid = (key >> 1) as u32;
                let plus = key & 1 != 0;
                let mut best_g: Option<(usize, i64, usize, usize)> = None;
                let mut second_g = 0usize;
                let mut s = gs;
                while s < ge {
                    let mut e = s + 1;
                    while e < ge && raw[e].1 - raw[e - 1].1 <= p.cluster_tol {
                        e += 1;
                    }
                    let cnt = e - s;
                    let med = raw[s + cnt / 2].1;
                    if cnt > best_g.map_or(0, |x| x.0) {
                        if let Some(prev) = best_g {
                            second_g = second_g.max(prev.0);
                        }
                        best_g = Some((cnt, med, s, e));
                    } else {
                        second_g = second_g.max(cnt);
                    }
                    s = e;
                }
                let Some((cnt, med, ws, we)) = best_g else {
                    continue;
                };
                competitor = competitor.max(second_g);
                match best {
                    Some((_, _, bc, _, _, _)) if cnt <= bc => {
                        competitor = competitor.max(cnt);
                    }
                    _ => {
                        if let Some((_, _, bc, _, _, _)) = best {
                            competitor = competitor.max(bc);
                        }
                        best = Some((rid, plus, cnt, med, ws, we));
                    }
                }
            }
            let (rid, plus, count, med, ws, we) = best?;
            if count < p.min_anchors || count < 2 * competitor {
                return None;
            }
            if rid as usize >= regions.len() {
                return None;
            }
            let rlen = regions[rid as usize].end - regions[rid as usize].start;
            if med >= rlen || med + l_i64 <= 0 {
                return None;
            }
            // 依据 winning cluster 锚点的 offset 分组生成 colinear 块。
            let mut anchors: Vec<(u32, i32)> = raw[ws..we]
                .iter()
                .map(|&(_, start, offp)| {
                    let d = (start - med).clamp(i16::MIN as i64, i16::MAX as i64) as i32;
                    (offp, d)
                })
                .collect();
            anchors.sort_unstable_by_key(|&(offp, _)| offp);
            struct Run {
                lo: u32,
                hi: u32,
                delta: i32,
            }
            let mut runs: Vec<Run> = Vec::new();
            for (offp, delta) in anchors {
                let lo = offp;
                let hi = offp
                    .saturating_add(k as u32)
                    .min(l.min(u32::MAX as usize) as u32);
                if let Some(last) = runs.last_mut() {
                    if last.delta == delta {
                        if lo < last.lo {
                            last.lo = lo;
                        }
                        if hi > last.hi {
                            last.hi = hi;
                        }
                        continue;
                    }
                }
                runs.push(Run { lo, hi, delta });
            }
            if runs.len() <= 1 || runs.iter().all(|r| r.delta == 0) {
                return Some((rid as usize, med, !plus, count, vec![(med, 0, l)]));
            }
            let mut pieces: Vec<(i64, usize, usize)> = Vec::with_capacity(runs.len());
            let mut lo_bound = 0usize;
            for ri in 0..runs.len() {
                let hi_bound = if ri + 1 == runs.len() {
                    l
                } else {
                    let a = runs[ri].hi as usize;
                    let b = runs[ri + 1].lo as usize;
                    let mid = (a + b) / 2;
                    mid.max(lo_bound + 1).min(l.saturating_sub(1))
                };
                if hi_bound > lo_bound {
                    let start = med + lo_bound as i64 + runs[ri].delta as i64;
                    pieces.push((start, lo_bound, hi_bound - lo_bound));
                }
                lo_bound = hi_bound;
            }
            if pieces.is_empty() {
                return None;
            }
            Some((rid as usize, med, !plus, count, pieces))
        })
    }
}

/// 单链聚类（复用调用方排序/簇缓冲）：相邻锚点起点差 > tol 则新簇。
/// 返回 (最大簇大小, 中位起点, 次大簇大小)。`v` 会被原地排序，`clusters`
/// 清空后复用（避免高命中 contig 上每键一次堆分配）。
pub(crate) fn cluster_stats_in_place(
    v: &mut [i64],
    tol: i64,
    clusters: &mut Vec<(usize, usize, usize)>,
) -> (usize, i64, usize) {
    v.sort_unstable();
    clusters.clear();
    let mut s = 0usize;
    for i in 1..=v.len() {
        if i == v.len() || v[i] - v[i - 1] > tol {
            clusters.push((s, i, i - s));
            s = i;
        }
    }
    clusters.sort_unstable_by_key(|c| std::cmp::Reverse(c.2));
    let (bs, be, bc) = clusters[0];
    let med = v[bs + (be - bs) / 2];
    let second = clusters.get(1).map_or(0, |c| c.2);
    (bc, med, second)
}

/// 单链聚类：相邻锚点起点差 > tol 则新簇。返回 (最大簇大小, 中位起点, 次大簇大小)。
pub(crate) fn cluster_stats(starts: &[i64], tol: i64) -> (usize, i64, usize) {
    let mut v = starts.to_vec();
    let mut clusters: Vec<(usize, usize, usize)> = Vec::new(); // (start_idx, end_idx, count)
    cluster_stats_in_place(&mut v, tol, &mut clusters)
}

// ---------------------------------------------------------------------------
// 投影 + 输出
// ---------------------------------------------------------------------------

fn base_idx(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// 参考区的短 k-mer 索引，用于给 PE 招募的 contig 定位。
///
/// 链接估计的 gap 有几十 bp 误差，直接投影会让整条 contig 错位（哪怕只差 1 bp
/// 都会让该段序列全部错误）。这里用较短的参考 k-mer（默认 ≤15）在链接给出的
/// 位置附近投票，把起点校正到参考坐标系的精确位置；参考只提供坐标，
/// 投影仍然使用样本 contig 的碱基。
struct RefineIndex {
    k: usize,
    // canonical → ((start << 6) | len)；len==0 视为缺失（高重复被丢弃）
    locs: FxHashMap<u64, u64>,
    // 紧凑位置表：低 1 位 = 反向，高 31 位 = region 坐标（与 pack_loc 同限）
    flat: Vec<u32>,
}

const MAX_OCC: usize = 64;

impl RefineIndex {
    fn build(refseq: &[u8], k: usize) -> Self {
        if refseq.len() < k {
            return RefineIndex {
                k,
                locs: FxHashMap::default(),
                flat: Vec::new(),
            };
        }
        let n = refseq.len() - k + 1;
        // 每 k-mer 位置先串成链表（map 值：高 32 位计数，低 32 位链头），
        // 再压成连续 flat 表。避免旧实现每 unique k-mer 一次 Vec 堆分配
        // （48Mb 大 region 上百万级分配是 PE 25s 的主因）。
        let mut locs: FxHashMap<u64, u64> =
            FxHashMap::with_capacity_and_hasher(n, Default::default());
        let mut next: Vec<u32> = Vec::with_capacity(n);
        let mut flat_all: Vec<u32> = Vec::with_capacity(n);
        for i in 0..n {
            let Some(f) = kmer::encode(&refseq[i..i + k]) else {
                continue;
            };
            let rc = kmer::revcomp(f, k);
            let canon = f.min(rc);
            let idx = flat_all.len() as u32;
            let rev = u32::from(f > rc);
            flat_all.push(((i as u32) << 1) | rev);
            use std::collections::hash_map::Entry;
            match locs.entry(canon) {
                Entry::Vacant(v) => {
                    next.push(u32::MAX);
                    v.insert((1u64 << 32) | u64::from(idx));
                }
                Entry::Occupied(mut o) => {
                    let old = *o.get();
                    let cnt = ((old >> 32) as u32).saturating_add(1).min(MAX_OCC as u32 + 1);
                    next.push(old as u32);
                    *o.get_mut() = ((cnt as u64) << 32) | u64::from(idx);
                }
            }
        }
        let mut flat: Vec<u32> = Vec::with_capacity(flat_all.len());
        for (_key, val) in locs.iter_mut() {
            let cnt = (*val >> 32) as usize;
            if cnt >= MAX_OCC {
                *val = 0;
                continue;
            }
            let mut node = *val as u32;
            let start = flat.len() as u32;
            while node != u32::MAX {
                flat.push(flat_all[node as usize]);
                node = next[node as usize];
            }
            let len = flat.len() as u32 - start;
            *val = (u64::from(start) << 6) | u64::from(len);
        }
        // 出现次数达到上限的 k-mer 过于重复，直接丢弃
        locs.retain(|_, v| *v != 0);
        RefineIndex { k, locs, flat }
    }

    /// 在 approx 附近找候选 contig 的真实起点；返回 (起点, 翻转, 命中数)。
    ///
    /// 朝向由 PE 链接给出（拼图阶段的朝向已由配对读数验证过）。这里只用
    /// 该朝向做坐标投票——若同时试正反两向，二者恒有相同的 canonical k-mer
    /// 命中数，反而无法区分。
    fn verify(&self, u: &Unitig, flip_hint: bool, approx: i64) -> Option<(i64, bool, usize)> {
        let l = u.seq.len();
        let k = self.k;
        if l < k || self.flat.is_empty() {
            return None;
        }
        const MAX_SHIFT: i64 = 1000;
        const MIN_HITS: usize = 8;
        let rc;
        let s: &[u8] = if flip_hint {
            rc = revcomp_seq(&u.seq);
            &rc
        } else {
            &u.seq
        };
        let mut starts: Vec<i64> = Vec::new();
        for off in 0..=l - k {
            let Some(f) = kmer::encode(&s[off..off + k]) else {
                continue;
            };
            let canon = f.min(kmer::revcomp(f, k));
            let Some(&enc) = self.locs.get(&canon) else {
                continue;
            };
            let start = (enc >> 6) as usize;
            let len = (enc & 63) as usize;
            for &packed in &self.flat[start..start + len] {
                let pos = (packed >> 1) as i64;
                let occ_rev = packed & 1 != 0;
                // s 已按 flip_hint 摆成 region 正链；只有与参考正向一致时才接受
                if (f > canon) != occ_rev {
                    continue;
                }
                let st = pos - off as i64;
                if (st - approx).abs() <= MAX_SHIFT {
                    starts.push(st);
                }
            }
        }
        if starts.len() < MIN_HITS {
            return None;
        }
        let (count, med, second) = cluster_stats(&starts, 0);
        if count < MIN_HITS || count < 2 * second {
            return None;
        }
        Some((med, flip_hint, count))
    }
}

pub fn extract_targets(
    contigs: &[Unitig],
    refs: &[RefRecord],
    regions: Vec<RegionDef>,
    p: &TargetParams,
) -> Result<TargetResult, CommonError> {
    extract_targets_with_links(contigs, refs, regions, &[], &[], p, None)
}

/// 完整流程：DNA 锚定 → 蛋白锚定（DNA 失败时）→ PE 链接逐轮招募 → 投影。
///
/// 三种来源的优先级固定为 DNA > 蛋白 > PE：contig 一旦被更可靠的方式放置，
/// 后续步骤不会覆盖它。PE 招募只把同一 region 内已锚定 contig 的邻居拉进来，
/// 且必须用参考短 k-mer 在链接位置附近重新定位成功；这样既消除了链接 gap
/// 估计误差导致的整体错位，也避免把重复序列招募到错误拷贝。
///
/// `dup`：`merge_gang_regions` 产出的注释（`--dup-groups` 路径）。给定时
/// purge 获得同组豁免输入，且函数在 purge 后填写 `hap`/`purge_exempt`；
/// region 索引必须与 `regions` 对应（即同一批合并后 region）。
pub fn extract_targets_with_links(
    contigs: &[Unitig],
    refs: &[RefRecord],
    regions: Vec<RegionDef>,
    cds: &[Cds],
    links: &[ScaffoldLink],
    p: &TargetParams,
    mut dup: Option<&mut DupAnnotation>,
) -> Result<TargetResult, CommonError> {
    let mut placements: Vec<Vec<TargetPlacement>> = vec![Vec::new(); regions.len()];
    // contig → (region, start, flip)：用于 PE 招募时判断邻居是否已放置
    let mut placed: FxHashMap<usize, (usize, i64, bool)> = FxHashMap::default();
    let mut stats = TargetStats {
        num_regions: regions.len(),
        ..TargetStats::default()
    };
    // 分段计时（RESEQ_DEBUG_TIMINGS 门控输出；见 TargetTimings 注释）
    let mut tg = TargetTimings::default();
    let mut tv = std::time::Instant::now();
    let mut mark = |v: &mut f64| {
        *v = tv.elapsed().as_secs_f64();
        tv = std::time::Instant::now();
    };

    // ---- 1. DNA 唯一 k-mer 锚定 ----
    // 每条 contig 的锚定是独立纯函数；真实数据上 gene region 参考索引可达
    // 数亿条 k-mer，串行扫描 1800 万 contig 会成为整个提取阶段的主瓶颈。
    // 并行收集后按 contig 顺序落盘，保持 placements 的顺序确定。
    let idx = TargetIndex::build(refs, &regions, p.seed_k);
    mark(&mut tg.dna_index);
    if p.indel_aware_paint {
        let dna_hits: Vec<(usize, PieceHit)> = contigs
            .par_iter()
            .enumerate()
            .filter_map(|(ci, u)| idx.place_contig_pieces(&u.seq, &regions, p).map(|hit| (ci, hit)))
            .collect();
        for (ci, (rid, start, flip, anchors, pieces)) in dna_hits {
            for (pstart, qstart, plen) in pieces {
                placements[rid].push(TargetPlacement {
                    qstart,
                    contig: ci,
                    start: pstart,
                    len: plen,
                    flip,
                    anchors,
                    source: PlacementSource::Dna,
                });
                stats.dna_placements += 1;
            }
            placed.insert(ci, (rid, start, flip));
        }
    } else {
        let dna_hits: Vec<(usize, usize, i64, bool, usize)> = contigs
            .par_iter()
            .enumerate()
            .filter_map(|(ci, u)| {
                idx.place_contig(&u.seq, &regions, p)
                    .map(|(rid, start, flip, anchors)| (ci, rid, start, flip, anchors))
            })
            .collect();
        for (ci, rid, start, flip, anchors) in dna_hits {
            placements[rid].push(TargetPlacement { qstart: 0,
                contig: ci,
                start,
                len: contigs[ci].seq.len(),
                flip,
                anchors,
                source: PlacementSource::Dna,
            });
            placed.insert(ci, (rid, start, flip));
            stats.dna_placements += 1;
        }
    }
    mark(&mut tg.dna_scan);

    // ---- 2. 蛋白锚定（抗同义/部分非同义突变） ----
    if !cds.is_empty() && p.protein_k >= 2 {
        let pp = ProteinParams {
            k: p.protein_k,
            // 蛋白锚点要求至少 k+3 个连续命中（即 ≥k+3 个氨基酸的完全相同片段）。
            // 随机序列出现 8 aa 偶然匹配并不罕见（~20^-8），会产生假锚定并
            // 被 PE 传播放大；提高门槛对真实同源基因仍很宽松。
            min_anchors: p.min_anchors.max(p.protein_k + 3),
            cluster_tol: 45,
        };
        let pidx = ProteinIndex::build(refs, cds, &regions, pp.k);
        stats.cds_used = pidx.cds_count();
        mark(&mut tg.prot_index);
        let prot_hits: Vec<(usize, usize, i64, bool, usize)> = contigs
            .par_iter()
            .enumerate()
            .filter_map(|(ci, u)| {
                if placed.contains_key(&ci) {
                    return None;
                }
                pidx.place_contig(&u.seq, &regions, &pp)
                    .map(|(rid, start, flip, anchors)| (ci, rid, start, flip, anchors))
            })
            .collect();
        for (ci, rid, start, flip, anchors) in prot_hits {
            placements[rid].push(TargetPlacement { qstart: 0,
                contig: ci,
                start,
                len: contigs[ci].seq.len(),
                flip,
                anchors,
                source: PlacementSource::Protein,
            });
            placed.insert(ci, (rid, start, flip));
            stats.protein_placements += 1;
        }
    }
    mark(&mut tg.prot_scan);

    // ---- 2b. 拼接受体蛋白锚定（miniprot 子进程；opt-in）----
    // 只投未摆放 contig：属内批钉死 missing=100% 零摆放，本通道的靶区就是
    // 种子层全灭的证据真空区；DNA/蛋白/PE 既有摆放一概不动。
    if let Some(sp) = &p.spliced {
        let so = crate::spliced::run_spliced(refs, cds, &regions, contigs, &placed, sp)?;
        stats.spliced_placements = so.pieces.len();
        stats.spliced_contigs = so.n_contigs_placed;
        stats.spliced_queries = so.n_queries;
        stats.spliced_no_cs = so.n_no_cs;
        for pc in so.pieces {
            placements[pc.region].push(TargetPlacement {
                qstart: pc.qstart,
                contig: pc.contig,
                start: pc.start,
                len: pc.len,
                flip: pc.flip,
                anchors: (pc.len / 3).max(1),
                source: PlacementSource::Spliced,
            });
            placed.insert(pc.contig, (pc.region, pc.start, pc.flip));
        }
    }
    mark(&mut tg.spliced);

    // ---- 3. PE 链接招募：邻居的起点用参考短 k-mer 校正后才投影 ----
    if !links.is_empty() {
        const MAX_ROUNDS: usize = 16;
        let vk = p.seed_k.min(15);
        // 每个 region 的参考短 k-mer 索引按需构建（参考坐标，不参与碱基填充）
        let mut refine: Vec<Option<RefineIndex>> = (0..regions.len()).map(|_| None).collect();
        for _ in 0..MAX_ROUNDS {
            let mut added = 0usize;
            for lk in links {
                let (a, b) = (lk.c1, lk.c2);
                if a >= contigs.len() || b >= contigs.len() {
                    continue;
                }
                let (known_is_a, other) = if placed.contains_key(&a) {
                    (true, b)
                } else if placed.contains_key(&b) {
                    (false, a)
                } else {
                    continue;
                };
                if placed.contains_key(&other) {
                    continue;
                }
                let (rid, start, flip) = placed[&if known_is_a { a } else { b }];
                let len_known = contigs[if known_is_a { a } else { b }].seq.len() as i64;
                let len_other = contigs[other].seq.len() as i64;
                // 链接坐标系与 region 坐标系的相对朝向：r=1 表示链接在 region 上是反向的
                let r = flip ^ if known_is_a { lk.flip1 } else { lk.flip2 };
                let flip_other = flip ^ lk.flip1 ^ lk.flip2;
                let backward = if known_is_a { r } else { !r };
                let approx = if backward {
                    start - len_other - lk.gap
                } else {
                    start + len_known + lk.gap
                };
                let rlen = regions[rid].end - regions[rid].start;
                if approx >= rlen || approx + len_other <= 0 {
                    continue;
                }
                let r = &regions[rid];
                let rseq = &refs[r.seqid_idx].seq[r.start as usize..r.end as usize];
                let ri = refine[rid].get_or_insert_with(|| RefineIndex::build(rseq, vk));
                let Some((start_exact, flip_exact, hits)) =
                    ri.verify(&contigs[other], flip_other, approx)
                else {
                    continue;
                };
                placements[rid].push(TargetPlacement { qstart: 0,
                    contig: other,
                    start: start_exact,
                    len: len_other as usize,
                    flip: flip_exact,
                    anchors: hits,
                    source: PlacementSource::Pe,
                });
                placed.insert(other, (rid, start_exact, flip_exact));
                stats.pe_placements += 1;
                added += 1;
            }
            if added == 0 {
                break;
            }
        }
    }
    mark(&mut tg.pe);

    // ---- 3b. 无参考同源救援（recall-first：不回写 placements，单独输出） ----
    // 物种特有/分歧过深的基因没有参考 k-mer，也没有可用的蛋白锚点：
    // - PE 链接通道：未放置 contig 与已锚定 contig 有 ≥novel_min_links 条
    //   一致方向的链接，且按 insert size 推算落在某基因区内；用链接做定位，
    //   不要求参考短 k-mer 重定位成功（RefineIndex 对无同源序列必然失败）。
    // - ORF 通道：未放置 contig 只要足够长且含足够长的无终止阅读框，
    //   就作为全局候选输出（没有坐标，交给下游/Helixer 扫描）。
    let mut novel: Vec<NovelPlacement> = Vec::new();
    let mut novel_alt: Vec<NovelPlacement> = Vec::new();
    let mut novel_groups: Vec<NovelAlleleGroup> = Vec::new();
    if p.novel_rescue {
        let mut ev: FxHashMap<usize, Vec<(usize, i64, bool)>> = FxHashMap::default();
        for lk in links {
            let (a, b) = (lk.c1, lk.c2);
            if a >= contigs.len() || b >= contigs.len() {
                continue;
            }
            let (known_is_a, other) = if placed.contains_key(&a) {
                (true, b)
            } else if placed.contains_key(&b) {
                (false, a)
            } else {
                continue;
            };
            if placed.contains_key(&other) {
                continue;
            }
            let u = &contigs[other];
            if u.seq.len() < p.novel_min_len {
                continue;
            }
            if p.sample_coverage_peak > 0.0 && u.cov_mean > 0.0 {
                let lam = p.sample_coverage_peak;
                // 单拷贝区间：排除高覆盖重复/低覆盖噪声片段。
                if u.cov_mean < 0.30 * lam || u.cov_mean > 1.70 * lam {
                    continue;
                }
            }
            let (rid, start, flip) = placed[&if known_is_a { a } else { b }];
            let len_known = contigs[if known_is_a { a } else { b }].seq.len() as i64;
            let len_other = u.seq.len() as i64;
            let r = flip ^ if known_is_a { lk.flip1 } else { lk.flip2 };
            let flip_other = flip ^ lk.flip1 ^ lk.flip2;
            let backward = if known_is_a { r } else { !r };
            let approx = if backward {
                start - len_other - lk.gap
            } else {
                start + len_known + lk.gap
            };
            let rlen = regions[rid].end - regions[rid].start;
            if approx >= rlen || approx + len_other <= 0 {
                continue;
            }
            ev.entry(other).or_default().push((rid, approx, flip_other));
        }

        let mut pe_novel: FxHashSet<usize> = FxHashSet::default();
        for (ci, evs) in ev {
            let total = evs.len();
            if total < p.novel_min_links {
                continue;
            }
            // 按 region 分组，取证据最多的 region 内的一致起点簇。
            let mut by_region: FxHashMap<usize, Vec<(i64, bool)>> = FxHashMap::default();
            for (rid, start, flip) in evs {
                by_region.entry(rid).or_default().push((start, flip));
            }
            let mut best: Option<(usize, usize, i64, bool)> = None;
            let mut keys: Vec<usize> = by_region.keys().copied().collect();
            keys.sort_unstable();
            for rid in keys {
                let v = &by_region[&rid];
                let starts: Vec<i64> = v.iter().map(|x| x.0).collect();
                let (count, med, second) = cluster_stats(&starts, 500);
                if count < p.novel_min_links || count < 2 * second {
                    continue;
                }
                let flips = v.iter().filter(|x| (x.0 - med).abs() <= 500 && x.1).count();
                let flip = flips * 2 >= count;
                match best {
                    Some((_, bc, _, _)) if count <= bc => {}
                    _ => best = Some((rid, count, med, flip)),
                }
            }
            let Some((rid, links_n, start, flip)) = best else {
                continue;
            };
            let aa = longest_orf_aa(&contigs[ci].seq);
            pe_novel.insert(ci);
            novel.push(NovelPlacement {
                contig: ci,
                region: Some(rid),
                start,
                flip,
                links: links_n,
                source: PlacementSource::PeNovel,
                orf_aa: aa,
                allele: None,
            });
        }

        if p.novel_min_orf_aa > 0 {
            let orf_hits: Vec<(usize, usize)> = contigs
                .par_iter()
                .enumerate()
                .filter_map(|(ci, u)| {
                    if placed.contains_key(&ci) || pe_novel.contains(&ci) {
                        return None;
                    }
                    if u.seq.len() < p.novel_min_len {
                        return None;
                    }
                    let aa = longest_orf_aa(&u.seq);
                    (aa >= p.novel_min_orf_aa).then_some((ci, aa))
                })
                .collect();
            for (ci, aa) in orf_hits {
                novel.push(NovelPlacement {
                    contig: ci,
                    region: None,
                    start: 0,
                    flip: false,
                    links: 0,
                    source: PlacementSource::Orf,
                    orf_aa: aa,
                    allele: None,
                });
            }
        }

        novel.sort_unstable_by_key(|n| (n.region.unwrap_or(usize::MAX), n.start, n.contig));
        // 无参考候选也做 primary/alt 分组：ORF 通道没有坐标，用共享 k-mer
        // 估计偏移/朝向，再在重叠段上复验一致性。alt 不进入主 novel 集合。
        let grouped = novel_allele::group_novel_alleles(
            contigs,
            &novel,
            &NovelAlleleParams {
                enabled: p.purge_alleles,
                min_identity: p.allele_min_identity,
                min_overlap: p.allele_min_overlap,
                min_overlap_bp: p.allele_min_bp,
                min_complexity: p.allele_min_complexity,
                max_shift: p.allele_max_shift,
                coverage_peak: p.sample_coverage_peak,
                max_cov_frac: p.allele_max_cov_frac,
                ..NovelAlleleParams::default()
            },
        );
        novel = grouped.primary;
        novel_alt = grouped.alt;
        novel_groups = grouped.groups;
        stats.novel_groups = grouped.stats.groups;
        stats.novel_alt_contigs = grouped.stats.alt_contigs;
        stats.novel_alt_bp = grouped.stats.alt_bp;
        stats.novel_pe = novel
            .iter()
            .filter(|n| matches!(n.source, PlacementSource::PeNovel))
            .count();
        stats.novel_orf = novel
            .iter()
            .filter(|n| matches!(n.source, PlacementSource::Orf))
            .count();
        stats.novel_bp = novel
            .iter()
            .map(|n| contigs[n.contig].seq.len() as u64)
            .sum();
    }
    mark(&mut tg.novel);

    // ---- 4. 等位识别 / purge（二倍体杂合位点） ----
    // gang 激活时把成员片段（region 局部坐标）交给 purge 做同组豁免；
    // 遍历顺序按 (lo, hi, name) 定序，保证并列时 dominant_member 的返回
    // 与 HashMap 迭代顺序无关。
    type GangRows = (Vec<Vec<(i64, i64)>>, Vec<Vec<(String, i64, i64)>>);
    let (gang_slices, gang_members): GangRows =
        match dup.as_ref() {
            Some(ann) => {
                let mut names: Vec<Vec<(String, i64, i64)>> =
                    vec![Vec::new(); placements.len()];
                for ((ri, name), &(lo, hi)) in &ann.member_slices {
                    names[*ri].push((name.clone(), lo, hi));
                }
                let mut slices: Vec<Vec<(i64, i64)>> = Vec::with_capacity(names.len());
                for row in &mut names {
                    // 全序：坐标 → 名字，HashMap 迭代顺序不外泄
                    row.sort_unstable_by(|a, b| (a.1, a.2, &a.0).cmp(&(b.1, b.2, &b.0)));
                    slices.push(row.iter().map(|&(_, lo, hi)| (lo, hi)).collect());
                }
                (slices, names)
            }
            None => (Vec::new(), Vec::new()),
        };
    // P1 剂量门：仅在长度与 region 数一致时生效（防御性，误配=关闭）。
    let expect_copies = p
        .expect_copies
        .as_deref()
        .filter(|ec| ec.len() == placements.len());
    let purge = allele::purge_alleles(
        contigs,
        &mut placements,
        &AlleleParams {
            enabled: p.purge_alleles,
            min_identity: p.allele_min_identity,
            min_overlap: p.allele_min_overlap,
            min_overlap_bp: p.allele_min_bp,
            min_complexity: p.allele_min_complexity,
            max_shift: p.allele_max_shift,
            coverage_peak: p.sample_coverage_peak,
            max_cov_frac: p.allele_max_cov_frac,
            polyploid: p.polyploid,
            pair_budget: p.allele_pair_budget,
        },
        dup.as_ref().map(|_| &gang_slices[..]),
        expect_copies,
    );
    if let Some(ann) = dup.as_mut() {
        ann.purge_exempt = purge.stats.gang_exempt_pairs;
        // 相位标注：成员 → 归属它（dominant）且交叠最大的 primary 摆放。
        for (ri, row) in gang_members.iter().enumerate() {
            if row.len() < 2 {
                continue;
            }
            let srow: Vec<(i64, i64)> = row.iter().map(|&(_, lo, hi)| (lo, hi)).collect();
            for (mi, (name, lo, hi)) in row.iter().enumerate() {
                let mut best: Option<(i64, usize)> = None; // (ov, contig)
                for pl in &placements[ri] {
                    if !matches!(pl.source, PlacementSource::Dna) {
                        continue;
                    }
                    if allele::dominant_member(&srow, pl.start, pl.len) != Some(mi) {
                        continue; // 骑缝/他员的摆放不代表这个拷贝
                    }
                    let end = pl.start + pl.len as i64;
                    let ov = end.min(*hi) - pl.start.max(*lo);
                    match best {
                        None => best = Some((ov, pl.contig)),
                        Some((bo, bc)) => {
                            if ov > bo || (ov == bo && pl.contig < bc) {
                                best = Some((ov, pl.contig));
                            }
                        }
                    }
                }
                if let Some((_, ci)) = best {
                    ann.hap.insert((ri, name.clone()), ci);
                }
            }
        }
    }
    stats.allele_groups = purge.stats.groups;
    stats.purged_placements = purge.stats.purged_placements;
    stats.purged_contigs = purge.stats.purged_contigs;
    stats.purged_bp = purge.stats.purged_bp;
    stats.het_sites = purge.stats.het_sites;
    stats.purge_aborted_regions = purge.stats.aborted_regions;
    stats.purge_aborted_placements = purge.stats.aborted_placements;
    stats.contigs_placed = placements
        .iter()
        .flatten()
        .map(|x| x.contig)
        .collect::<FxHashSet<_>>()
        .len();
    // 来源计数也以 purge 后的 placement 为准，避免 summary 中
    // placements 与 dna/protein/pe 三项对不上。
    stats.dna_placements = placements
        .iter()
        .flatten()
        .filter(|x| matches!(x.source, PlacementSource::Dna))
        .count();
    stats.protein_placements = placements
        .iter()
        .flatten()
        .filter(|x| matches!(x.source, PlacementSource::Protein))
        .count();
    stats.pe_placements = placements
        .iter()
        .flatten()
        .filter(|x| matches!(x.source, PlacementSource::Pe))
        .count();
    mark(&mut tg.purge);
    // 每个区域的投影/逐位投票互相独立，按区域并行；collect 保序，
    // 因此输出与串行版本逐字节一致。
    let out: Vec<TargetRegion> = placements
        .into_par_iter()
        .zip(regions.into_par_iter())
        .map(|(mut pls, def)| {
            let len = (def.end - def.start).max(0) as usize;
            let mut counts: Vec<[u16; 4]> = vec![[0u16; 4]; len];
            pls.sort_unstable_by_key(|x| (x.start, std::cmp::Reverse(x.len)));

            for pl in &pls {
                let u = &contigs[pl.contig];
                let s: Cow<'_, [u8]> = if pl.flip {
                    Cow::Owned(revcomp_seq(&u.seq))
                } else {
                    Cow::Borrowed(&u.seq)
                };
                let seg = &s[pl.qstart..(pl.qstart + pl.len).min(s.len())];
                for (i, &b) in seg.iter().enumerate() {
                    let rp = pl.start + i as i64;
                    if rp < 0 || rp >= len as i64 {
                        continue;
                    }
                    if let Some(bi) = base_idx(b) {
                        let slot = &mut counts[rp as usize][bi];
                        *slot = slot.saturating_add(1).min(p.max_depth);
                    }
                }
            }

            let mut seq = Vec::with_capacity(len);
            let mut depth_sum = 0u64;
            let mut covered = 0u64;
            for c in &counts {
                let c4 = [c[0] as u32, c[1] as u32, c[2] as u32, c[3] as u32];
                let total = c4[0] + c4[1] + c4[2] + c4[3];
                if total == 0 {
                    seq.push(b'N');
                    continue;
                }
                // 4 路 argmax（并列取索引最小）：与原 (票数降序, 索引升序)
                // 排序首个元素等价，免每碱基一次 Vec 分配 + sort
                let mut best = 0usize;
                for j in 1..4 {
                    if c4[j] > c4[best] {
                        best = j;
                    }
                }
                if (c4[best] as f64) / (total as f64) < p.min_majority {
                    // 有读数但票数不过半：保守填 N，且不计入 covered。
                    seq.push(b'N');
                    continue;
                }
                seq.push(b"ACGT"[best]);
                covered += 1;
                depth_sum += total as u64;
            }
            TargetRegion {
                def,
                seq,
                depth_sum,
                covered,
                placements: pls,
            }
        })
        .collect();
    mark(&mut tg.vote);

    // 汇总统计在并行投影之后统一结算。
    stats.placements = out.iter().map(|r| r.placements.len()).sum();
    stats.regions_with_contigs = out.iter().filter(|r| !r.placements.is_empty()).count();
    stats.missing_regions = out.len() - stats.regions_with_contigs;
    stats.total_region_bp = out
        .iter()
        .map(|r| (r.def.end - r.def.start).max(0) as u64)
        .sum();
    stats.covered_bp = out.iter().map(|r| r.covered).sum();
    Ok(TargetResult {
        regions: out,
        stats,
        timings: tg,
        purge,
        novel,
        novel_alt,
        novel_groups,
        dup: None,
        pruned_genes: Vec::new(),
    })
}

/// 最长无终止密码子阅读框（aa），6 帧。用于"是否像编码序列"的粗筛。
pub(crate) fn longest_orf_aa(seq: &[u8]) -> usize {
    fn frames(s: &[u8]) -> usize {
        let mut best = 0usize;
        for f in 0..3 {
            let mut run = 0usize;
            let mut i = f;
            while i + 3 <= s.len() {
                let c = &s[i..i + 3];
                let stop = c.eq_ignore_ascii_case(b"TAA")
                    || c.eq_ignore_ascii_case(b"TAG")
                    || c.eq_ignore_ascii_case(b"TGA");
                if stop {
                    best = best.max(run);
                    run = 0;
                } else {
                    run += 1;
                }
                i += 3;
            }
            best = best.max(run);
        }
        best
    }
    let rc = revcomp_seq(seq);
    frames(seq).max(frames(&rc))
}

fn sanitize_id(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_ascii_graphic() && c != '>' && c != '|' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

pub fn write_region_fasta(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    for (i, r) in res.regions.iter().enumerate() {
        let seqid = &refs[r.def.seqid_idx].accession;
        let cov = if r.seq.is_empty() {
            0.0
        } else {
            r.covered as f64 / r.seq.len() as f64
        };
        let depth = if r.covered == 0 {
            0.0
        } else {
            r.depth_sum as f64 / r.covered as f64
        };
        writeln!(
            w,
            ">TARGET_{} region={}:{}-{} genes={} contigs={} covered={:.3} depth={:.1}",
            i + 1,
            sanitize_id(seqid),
            r.def.start,
            r.def.end,
            r.def.genes.len(),
            r.placements.len(),
            cov,
            depth
        )?;
        for chunk in r.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

/// 单基因记录：从所属 region 的投影序列中切出基因体。
pub fn write_gene_fasta(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    let mut used: FxHashMap<String, usize> = FxHashMap::default();
    for r in &res.regions {
        let seqid = &refs[r.def.seqid_idx].accession;
        for g in &r.def.genes {
            let a = (g.start - r.def.start).max(0).min(r.seq.len() as i64) as usize;
            let b = (g.end - r.def.start).max(0).min(r.seq.len() as i64) as usize;
            if b <= a {
                continue;
            }
            let n = used.entry(g.name.clone()).or_insert(0);
            *n += 1;
            let id = if *n == 1 {
                sanitize_id(&g.name)
            } else {
                format!("{}_{}", sanitize_id(&g.name), *n)
            };
            writeln!(
                w,
                ">{} region={}:{}-{} strand={} covered={}",
                id,
                sanitize_id(seqid),
                g.start,
                g.end,
                g.strand,
                r.seq[a..b].iter().filter(|&&c| c != b'N').count()
            )?;
            for chunk in r.seq[a..b].chunks(80) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
    }
    w.flush()
}

pub fn write_placements(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(
        w,
        "region\tseqid\tstart\tend\tcontig\tcontig_start\tcontig_end\tstrand\tanchors\tsource"
    )?;
    for (i, r) in res.regions.iter().enumerate() {
        let seqid = &refs[r.def.seqid_idx].accession;
        for pl in &r.placements {
            writeln!(
                w,
                "TARGET_{}\t{}\t{}\t{}\tNODE_{}\t{}\t{}\t{}\t{}\t{}",
                i + 1,
                sanitize_id(seqid),
                r.def.start,
                r.def.end,
                pl.contig + 1,
                pl.start,
                pl.start + pl.len as i64,
                if pl.flip { '-' } else { '+' },
                pl.anchors,
                pl.source.as_str()
            )?;
        }
    }
    w.flush()
}

// ---------------------------------------------------------------------------
// 等位清理输出
// ---------------------------------------------------------------------------

/// 被 purge 的等位/冗余 contig 序列（按参考方向输出，便于与 primary 对齐）。
pub fn write_purged_fasta(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    for (i, pp) in res.purge.purged.iter().enumerate() {
        let r = &res.regions[pp.region];
        let seqid = &refs[r.def.seqid_idx].accession;
        let u = &contigs[pp.placement.contig];
        let s: Cow<'_, [u8]> = if pp.placement.flip {
            Cow::Owned(revcomp_seq(&u.seq))
        } else {
            Cow::Borrowed(&u.seq)
        };
        let ref_start = r.def.start + pp.placement.start;
        let ref_end = ref_start + pp.placement.len as i64;
        writeln!(
            w,
            ">PURGED_{} contig=NODE_{} region=TARGET_{} ref={}:{}-{} class={} identity={:.4} overlap={} shift={} het={} cov={:.1} primary=NODE_{}",
            i + 1,
            pp.placement.contig + 1,
            pp.region + 1,
            sanitize_id(seqid),
            ref_start,
            ref_end,
            pp.class.as_str(),
            pp.identity,
            pp.overlap_bp,
            pp.shift,
            pp.het_sites,
            u.cov_mean,
            pp.primary_contig + 1
        )?;
        for chunk in s.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

/// 等位组明细：primary 与每个被 purge 的成员各一行。
pub fn write_alleles_tsv(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(
        w,
        "region\tseqid\tgroup\tclass\trole\tcontig\tstart\tend\tstrand\tcov\tanchors\tsource\toverlap_bp\tidentity\tshift\thet_sites\tprimary"
    )?;
    // (region, contig) -> purged 记录
    let mut alt_map: FxHashMap<(usize, usize), &PurgedPlacement> = FxHashMap::default();
    for pp in &res.purge.purged {
        alt_map.insert((pp.region, pp.placement.contig), pp);
    }
    for (gi, g) in res.purge.groups.iter().enumerate() {
        let r = &res.regions[g.region];
        let seqid = &refs[r.def.seqid_idx].accession;
        if let Some(pp) = r.placements.iter().find(|p| p.contig == g.primary_contig) {
            writeln!(
                w,
                "TARGET_{}\t{}\t{}\t{}\tprimary\tNODE_{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t1.0000\t0\t{}\t-",
                g.region + 1,
                sanitize_id(seqid),
                gi + 1,
                g.class.as_str(),
                pp.contig + 1,
                pp.start,
                pp.start + pp.len as i64,
                if pp.flip { '-' } else { '+' },
                contigs[pp.contig].cov_mean,
                pp.anchors,
                pp.source.as_str(),
                g.overlap_bp,
                g.het_sites
            )?;
        }
        for &c in &g.alt_contigs {
            if let Some(pp) = alt_map.get(&(g.region, c)) {
                let pl = &pp.placement;
                writeln!(
                    w,
                    "TARGET_{}\t{}\t{}\t{}\talt\tNODE_{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.4}\t{}\t{}\tNODE_{}",
                    g.region + 1,
                    sanitize_id(seqid),
                    gi + 1,
                    pp.class.as_str(),
                    pl.contig + 1,
                    pl.start,
                    pl.start + pl.len as i64,
                    if pl.flip { '-' } else { '+' },
                    contigs[pl.contig].cov_mean,
                    pl.anchors,
                    pl.source.as_str(),
                    pp.overlap_bp,
                    pp.identity,
                    pp.shift,
                    pp.het_sites,
                    g.primary_contig + 1
                )?;
            }
        }
    }
    w.flush()
}

/// 候选杂合位点（primary 与 alt 都非 N 且碱基不同）。
pub fn write_het_tsv(path: &Path, res: &TargetResult, refs: &[RefRecord]) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(
        w,
        "region\tseqid\tref_pos\tprimary_contig\talt_contig\tprimary\talt\tshift"
    )?;
    for h in &res.purge.het {
        let r = &res.regions[h.region];
        let seqid = &refs[r.def.seqid_idx].accession;
        writeln!(
            w,
            "TARGET_{}\t{}\t{}\tNODE_{}\tNODE_{}\t{}\t{}\t{}",
            h.region + 1,
            sanitize_id(seqid),
            r.def.start + h.region_pos + 1,
            h.primary_contig + 1,
            h.alt_contig + 1,
            h.primary as char,
            h.alt as char,
            h.shift
        )?;
    }
    w.flush()
}

// ---------------------------------------------------------------------------
// 无参考同源救援输出 + 基因级清单
// ---------------------------------------------------------------------------

/// 无参考同源的救援候选序列：每条前后各 pad 个 N，单独成记录，便于
/// Helixer/BUSCO 等工具直接扫描。序列按组装方向输出，flip 在 header 标注。
fn novel_allele_meta(a: &NovelAlleleMember) -> String {
    let role = if a.primary_contig.is_none() {
        "primary"
    } else {
        "alt"
    };
    let mut s = format!(
        " allele_group={} role={} identity={:.4} overlap_bp={} offset={} reverse={}",
        a.group, role, a.identity, a.overlap_bp, a.offset, a.reverse
    );
    if let Some(pc) = a.primary_contig {
        s.push_str(&format!(" primary=NODE_{}", pc + 1));
    }
    s
}

fn write_novel_fasta_set(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    items: &[NovelPlacement],
    prefix: &str,
    pad: usize,
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    let n_pad = vec![b'N'; pad];
    for (i, n) in items.iter().enumerate() {
        let u = &contigs[n.contig];
        let mut meta = format!(
            "contig=NODE_{} source={} len={} cov={:.1} orf_aa={} links={} flip={}",
            n.contig + 1,
            n.source.as_str(),
            u.seq.len(),
            u.cov_mean,
            n.orf_aa,
            n.links,
            n.flip
        );
        if let Some(a) = &n.allele {
            meta.push_str(&novel_allele_meta(a));
        }
        if let Some(ri) = n.region {
            let r = &res.regions[ri];
            let seqid = &refs[r.def.seqid_idx].accession;
            meta.push_str(&format!(
                " region=TARGET_{} ref={}:{}-{} est_start={}",
                ri + 1,
                sanitize_id(seqid),
                (r.def.start + n.start).max(0),
                (r.def.start + n.start + u.seq.len() as i64).max(0),
                n.start
            ));
        }
        writeln!(w, ">{}_{} {}", prefix, i + 1, meta)?;
        if pad > 0 {
            w.write_all(&n_pad)?;
            w.write_all(b"\n")?;
        }
        for chunk in u.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
        if pad > 0 {
            w.write_all(&n_pad)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

pub fn write_novel_fasta(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    pad: usize,
) -> std::io::Result<()> {
    write_novel_fasta_set(path, res, refs, contigs, &res.novel, "NOVEL", pad)
}

/// 同 locus 的 alt 候选单独输出，便于下游一起扫描但不混入主 novel 集合。
pub fn write_novel_alt_fasta(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    pad: usize,
) -> std::io::Result<()> {
    write_novel_fasta_set(path, res, refs, contigs, &res.novel_alt, "NOVEL_ALT", pad)
}

/// 救援候选的 GFF3：坐标是"pad 之后"的记录内坐标；带 region/ref 证据。
fn write_novel_gff3_set(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    items: &[NovelPlacement],
    prefix: &str,
    pad: usize,
    label: &str,
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(w, "##gff-version 3")?;
    writeln!(
        w,
        "# reseq novel {label}: 无参考同源的 PE-link / ORF 候选，pad={pad}"
    )?;
    for (i, n) in items.iter().enumerate() {
        let u = &contigs[n.contig];
        let name = format!("{}_{}", prefix, i + 1);
        writeln!(w, "##sequence-region {} 1 {}", name, pad * 2 + u.seq.len())?;
        let mut attr = format!(
            "ID={};contig=NODE_{};source={};len={};cov={:.1};orf_aa={};links={};flip={}",
            name,
            n.contig + 1,
            n.source.as_str(),
            u.seq.len(),
            u.cov_mean,
            n.orf_aa,
            n.links,
            n.flip
        );
        if let Some(a) = &n.allele {
            let role = if a.primary_contig.is_none() {
                "primary"
            } else {
                "alt"
            };
            attr.push_str(&format!(
                ";allele_group={};role={};identity={:.4};overlap_bp={};offset={};reverse={}",
                a.group, role, a.identity, a.overlap_bp, a.offset, a.reverse
            ));
            if let Some(pc) = a.primary_contig {
                attr.push_str(&format!(";primary=NODE_{}", pc + 1));
            }
        }
        let mut strand = '.';
        if let Some(ri) = n.region {
            let r = &res.regions[ri];
            let seqid = &refs[r.def.seqid_idx].accession;
            attr.push_str(&format!(
                ";region=TARGET_{};ref={}:{}-{};est_start={}",
                ri + 1,
                sanitize_id(seqid),
                (r.def.start + n.start).max(0),
                (r.def.start + n.start + u.seq.len() as i64).max(0),
                n.start
            ));
            if n.flip {
                strand = '-';
            } else {
                strand = '+';
            }
        }
        writeln!(
            w,
            "{}\treseq\tnovel_contig\t{}\t{}\t.\t{}\t.\t{}",
            name,
            pad + 1,
            pad + u.seq.len(),
            strand,
            attr
        )?;
    }
    w.flush()
}

pub fn write_novel_gff3(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    pad: usize,
) -> std::io::Result<()> {
    write_novel_gff3_set(
        path,
        res,
        refs,
        contigs,
        &res.novel,
        "NOVEL",
        pad,
        "primary candidates",
    )
}

pub fn write_novel_alt_gff3(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    pad: usize,
) -> std::io::Result<()> {
    write_novel_gff3_set(
        path,
        res,
        refs,
        contigs,
        &res.novel_alt,
        "NOVEL_ALT",
        pad,
        "alt candidates",
    )
}

/// novel 等位组明细（与 `target_alleles.tsv` 对应）。
pub fn write_novel_alleles_tsv(
    path: &Path,
    res: &TargetResult,
    contigs: &[Unitig],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(
        w,
        "group\tprimary_contig\tprimary_len\tprimary_source\talt_contig\talt_len\talt_source\tclass\tidentity\toverlap_bp\toffset\treverse"
    )?;
    let prim: FxHashMap<usize, &NovelPlacement> = res.novel.iter().map(|n| (n.contig, n)).collect();
    let alts: FxHashMap<usize, &NovelPlacement> =
        res.novel_alt.iter().map(|n| (n.contig, n)).collect();
    for g in &res.novel_groups {
        let Some(p) = prim.get(&g.primary_contig) else {
            continue;
        };
        for &ac in &g.alt_contigs {
            let Some(a) = alts.get(&ac) else {
                continue;
            };
            let (identity, overlap_bp, offset, reverse) = a
                .allele
                .as_ref()
                .map(|x| (x.identity, x.overlap_bp, x.offset, x.reverse))
                .unwrap_or((0.0, 0, 0, false));
            writeln!(
                w,
                "{}\tNODE_{}\t{}\t{}\tNODE_{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}",
                g.id,
                p.contig + 1,
                contigs[p.contig].seq.len(),
                p.source.as_str(),
                a.contig + 1,
                contigs[a.contig].seq.len(),
                a.source.as_str(),
                g.class.as_str(),
                identity,
                overlap_bp,
                offset,
                reverse
            )?;
        }
    }
    w.flush()
}

/// G4 画布裁剪配套：仅保留区间完整落在某个 region 内的 CDS（与
/// [`crate::spliced::run_spliced`] 的 RegionLookup 同款语义：跨界一律弃，
/// 宁弃不错放）。被裁基因不进 region，其 CDS 因此整体出队——蛋白锚定与
/// spliced 查询库都只吃保留子集（省下真金白银的引擎时间）。region 同 ref 内
/// 互斥（build_regions 合并产物），起点序不晚于 c.start 的最后一条即唯一候选。
/// **只在裁剪画布上被调用**（CLI 侧以 gene_drop.is_some() 守门）——默认路径
/// 逐字节不变。
pub fn filter_cds_to_regions(cds: &[Cds], refs: &[RefRecord], regions: &[RegionDef]) -> Vec<Cds> {
    let mut seq_idx: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for (i, r) in refs.iter().enumerate() {
        seq_idx.insert(r.accession.as_str(), i);
    }
    let mut per_ref: std::collections::HashMap<usize, Vec<(i64, i64)>> =
        std::collections::HashMap::new();
    for r in regions {
        per_ref.entry(r.seqid_idx).or_default().push((r.start, r.end));
    }
    for v in per_ref.values_mut() {
        v.sort_unstable();
    }
    cds.iter()
        .filter(|c| match seq_idx.get(c.seqid.as_str()) {
            Some(&si) => match per_ref.get(&si) {
                Some(list) => {
                    let pos = list.partition_point(|x| x.0 <= c.start);
                    if pos == 0 {
                        return false;
                    }
                    let (s, e) = list[pos - 1];
                    c.start >= s && c.end <= e
                }
                None => false,
            },
            None => false,
        })
        .cloned()
        .collect()
}

/// 基因级清单（recall-first）：每个参考基因一行，给出提取状态/覆盖率/一致性
/// 以及区域内的 placement 来源，便于挑出 missing/partial 基因做后续救援。
pub fn write_gene_manifest(
    path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    let with_dup = res.dup.is_some();
    writeln!(
        w,
        "gene_id\tseqid\tstart\tend\tstrand\tregion\tregion_has_contig\tgene_len\tcovered_bp\tcovered_frac\tidentity\tstatus\tplacements\tsources\tnovel_in_region{}",
        if with_dup {
            "\tdup_group\tdup_share\tdup_hap\tdup_dosage"
        } else {
            ""
        }
    )?;
    let novel_in_region: Vec<usize> = {
        let mut v = vec![0usize; res.regions.len()];
        for n in &res.novel {
            if let Some(ri) = n.region {
                v[ri] += 1;
            }
        }
        v
    };
    let mut used: FxHashMap<String, usize> = FxHashMap::default();
    for (ri, r) in res.regions.iter().enumerate() {
        let seqid = &refs[r.def.seqid_idx].accession;
        let refseq = &refs[r.def.seqid_idx].seq;
        for g in &r.def.genes {
            let a = (g.start - r.def.start).max(0).min(r.seq.len() as i64) as usize;
            let b = (g.end - r.def.start).max(0).min(r.seq.len() as i64) as usize;
            let (covered, ident_num, ident_den) = if b > a {
                let mut covered = 0usize;
                let mut num = 0usize;
                let mut den = 0usize;
                for (k, &base) in r.seq[a..b].iter().enumerate() {
                    if base == b'N' {
                        continue;
                    }
                    covered += 1;
                    let rp = r.def.start + a as i64 + k as i64;
                    if rp >= 0 && (rp as usize) < refseq.len() {
                        let rb = refseq[rp as usize].to_ascii_uppercase();
                        if matches!(rb, b'A' | b'C' | b'G' | b'T') {
                            den += 1;
                            if rb == base {
                                num += 1;
                            }
                        }
                    }
                }
                (covered, num, den)
            } else {
                (0, 0, 0)
            };
            let len = (b - a).max(1);
            let frac = covered as f64 / len as f64;
            let ident = if ident_den > 0 {
                ident_num as f64 / ident_den as f64
            } else {
                0.0
            };
            let status = if covered == 0 {
                "missing"
            } else if frac >= 0.9 {
                "full"
            } else {
                "partial"
            };
            let mut placements = 0usize;
            let mut has_dna = false;
            let mut has_prot = false;
            let mut has_spliced = false;
            let mut has_pe = false;
            let mut has_pr = false;
            for pl in &r.placements {
                let ps = pl.start.max(a as i64);
                let pe = (pl.start + pl.len as i64).min(b as i64);
                if pe > ps {
                    placements += 1;
                    match pl.source {
                        PlacementSource::Dna => has_dna = true,
                        PlacementSource::Protein => has_prot = true,
                        PlacementSource::Spliced => has_spliced = true,
                        PlacementSource::Pe | PlacementSource::PeNovel => has_pe = true,
                        PlacementSource::Orf => {}
                        PlacementSource::PanRescue => has_pr = true,
                    }
                }
            }
            let mut sources = Vec::new();
            if has_dna {
                sources.push("dna");
            }
            if has_prot {
                sources.push("protein");
            }
            if has_spliced {
                sources.push("spliced");
            }
            if has_pe {
                sources.push("pe");
            }
            if has_pr {
                sources.push("panrescue");
            }
            let mut src = sources.join(",");
            if src.is_empty() {
                src.push('-');
            }
            let base_id = sanitize_id(&g.name);
            let cnt = used.entry(base_id.clone()).or_insert(0);
            *cnt += 1;
            let id = if *cnt == 1 {
                base_id
            } else {
                format!("{}_{}", base_id, *cnt)
            };
            // --dup-groups 启用时追加四列：所属 gang（--species 模式下来自
            // pan-locus，值即 locus id；逗号连接多个=链式连通）、
            // 堆回语义（direct=直接证据覆盖 / shared=含兄弟成员借来的共识 /
            // xspecies=同 pan-locus 跨物种借来的共识（仅 --species 模式，含
            // 物种间分歧）/ none=成员但无可用序列 / -=同域非成员（被吸收的邻居基因））、
            // dup_hap=携带该成员 primary 摆放的 contig（同一 contig = 同一份
            // 共识来源，即"这份拷贝落在哪个单倍型集"）、dup_dosage=成员体上
            // 保留摆放 cov_mean 的覆盖均值 / λ（样本拷贝数提示；由 dup_dosage()
            // 预填，λ 未知或成员不在切片表输出 -）。
            let dup_tail = if let Some(ann) = &res.dup {
                let grp = match ann.gang_of_region.get(ri) {
                    Some(v) if !v.is_empty() => v.join(","),
                    _ => "-".to_string(),
                };
                let is_member = ann.member.contains(&(ri, g.name.clone()));
                let share = if is_member {
                    match ann.copied.get(&(ri, g.name.clone())) {
                        Some(&c) if c > 0 => "shared",
                        _ => {
                            if ann.xfilled.contains_key(&(ri, g.name.clone())) {
                                "xspecies"
                            } else if covered == 0 {
                                "none"
                            } else {
                                "direct"
                            }
                        }
                    }
                } else {
                    "-"
                };
                let hap = ann
                    .hap
                    .get(&(ri, g.name.clone()))
                    .map_or_else(|| "-".to_string(), |ci| format!("c{ci}"));
                let dosage = match ann.dosage.get(&(ri, g.name.clone())) {
                    Some(d) => format!("{d:.2}"),
                    None => "-".to_string(),
                };
                format!("\t{grp}\t{share}\t{hap}\t{dosage}")
            } else {
                String::new()
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\tTARGET_{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{}\t{}\t{}\t{}{}",
                id,
                sanitize_id(seqid),
                g.start + 1,
                g.end,
                g.strand,
                ri + 1,
                if r.placements.is_empty() { 0 } else { 1 },
                g.end - g.start,
                covered,
                frac,
                ident,
                status,
                placements,
                src,
                novel_in_region[ri],
                dup_tail
            )?;
        }
    }
    // G4 画布裁剪：被裁基因出 unevaluated 行（未评估 ≠ 无证据；covered/identity
    // 三列给 "-" 防与"真零覆盖 0"混淆）。坐标制式与常规行一致（1-based start）。
    if !res.pruned_genes.is_empty() {
        let mut pg: Vec<&Gene> = res.pruned_genes.iter().collect();
        pg.sort_by(|a, b| (&a.seqid, a.start, &a.name).cmp(&(&b.seqid, b.start, &b.name)));
        let dup_cols = if with_dup { "\t-\t-\t-\t-" } else { "" };
        for g in pg {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t-\t0\t{}\t-\t-\t-\tunevaluated\t0\t-\t0{}",
                g.name,
                sanitize_id(&g.seqid),
                g.start + 1,
                g.end,
                g.strand,
                g.end - g.start,
                dup_cols
            )?;
        }
    }
    w.flush()
}

// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PseudoMode {
    /// 每条有基因区的参考序列输出一条伪染色体：长度 = 参考长度 + 2×pad，
    /// 坐标 = 参考坐标 + pad，基因区外全部为 N。
    Chrom,
    /// 每个合并后的 target region 输出一条伪序列：长度 = region 长度 + 2×pad。
    Region,
}

impl PseudoMode {
    pub fn as_str(self) -> &'static str {
        match self {
            PseudoMode::Chrom => "chrom",
            PseudoMode::Region => "region",
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct PseudoStats {
    pub records: usize,
    pub total_bp: u64,
    pub contig_features: usize,
    pub genes: usize,
    pub genes_full: usize,
    pub genes_partial: usize,
    pub genes_missing: usize,
}

fn source_rank(s: PlacementSource) -> u8 {
    match s {
        PlacementSource::Dna => 0,
        PlacementSource::Protein => 1,
        PlacementSource::Spliced => 2,
        PlacementSource::Pe => 3,
        PlacementSource::PeNovel => 4,
        PlacementSource::Orf => 5,
        PlacementSource::PanRescue => 6,
    }
}

/// GFF3 属性值转义（只保留安全字符）。
fn gff_attr(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-' | ':' | '/') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

/// 把一条 contig 按放置坐标写入 canvas；只填 N 位置（高优先级先写）。
fn paint_placement(
    seq: &mut [u8],
    origin: i64,
    lo: i64,
    hi: i64,
    pl: &TargetPlacement,
    u: &Unitig,
) {
    let s: Cow<'_, [u8]> = if pl.flip {
        Cow::Owned(revcomp_seq(&u.seq))
    } else {
        Cow::Borrowed(&u.seq)
    };
    let seg = &s[pl.qstart..(pl.qstart + pl.len).min(s.len())];
    for (i, &b) in seg.iter().enumerate() {
        let p = origin + pl.start + i as i64;
        if p < lo || p >= hi {
            continue;
        }
        let idx = p as usize;
        if seq[idx] == b'N' && b != b'N' {
            seq[idx] = b.to_ascii_uppercase();
        }
    }
}

/// 用 region 共识序列填补伪染色体上仍为 N 的位置（不覆盖已涂上的 contig 碱基）。
///
/// `--fill-gaps` 开启时 region.seq 已被 reads 共识补洞；这里把同一坐标上的
/// 非 N 碱基同步到 pseudo，保证 regions/genes/pseudo 三套输出一致。未开启时
/// region.seq 的缺口本来就是 N，此函数不改变任何输出。
fn fill_pseudo_from_region(seq: &mut [u8], origin: i64, lo: i64, hi: i64, r: &TargetRegion) {
    for (i, &b) in r.seq.iter().enumerate() {
        if b == b'N' {
            continue;
        }
        let p = origin + i as i64;
        if p < lo || p >= hi {
            continue;
        }
        if seq[p as usize] == b'N' {
            seq[p as usize] = b;
        }
    }
}

/// 只把 xspecies 借来的碱基（`DupAnnotation::xfill_pos` 记录的坐标）同步进
/// 伪染色体（只填 N）。未开 `--fill-gaps` / `--local-assemble` 时 region.seq
/// 里的 xspecies 填充不会经过 `fill_pseudo_from_region`，此函数补上这一步；
/// 非 pan 跑法坐标表为空，不改变任何输出（第二套等位 pseudo 不调用）。
fn fill_pseudo_xspecies(
    seq: &mut [u8],
    origin: i64,
    lo: i64,
    hi: i64,
    r: &TargetRegion,
    dup: Option<&DupAnnotation>,
    ri: usize,
) {
    let Some(ann) = dup else { return };
    let Some(pos) = ann.xfill_pos.get(&ri) else {
        return;
    };
    for &i in pos {
        let b = r.seq[i];
        if b == b'N' {
            continue;
        }
        let p = origin + i as i64;
        if p < lo || p >= hi {
            continue;
        }
        if seq[p as usize] == b'N' {
            seq[p as usize] = b;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_pseudo_features(
    w: &mut impl Write,
    pseudo_name: &str,
    region_idx: usize,
    r: &TargetRegion,
    refs: &[RefRecord],
    seq: &[u8],
    origin: i64,
    lo: i64,
    hi: i64,
    pls: &[&TargetPlacement],
    dup: Option<&DupAnnotation>,
    used_ids: &mut FxHashMap<String, usize>,
    stats: &mut PseudoStats,
) -> std::io::Result<()> {
    let seqid = &refs[r.def.seqid_idx].accession;
    let refseq = &refs[r.def.seqid_idx].seq;

    // contig 来源特征
    for pl in pls {
        let a0 = (origin + pl.start).max(lo);
        let a1 = (origin + pl.start + pl.len as i64).min(hi);
        if a1 <= a0 {
            continue;
        }
        writeln!(
            w,
            "{}\treseq\tcontig\t{}\t{}\t.\t{}\t.\tID=NODE_{};Name=NODE_{};source={};anchors={};region=TARGET_{};ref={}:{}-{}",
            pseudo_name,
            a0 + 1,
            a1,
            if pl.flip { '-' } else { '+' },
            pl.contig + 1,
            pl.contig + 1,
            pl.source.as_str(),
            pl.anchors,
            region_idx + 1,
            gff_attr(seqid),
            r.def.start,
            r.def.end
        )?;
        stats.contig_features += 1;
    }

    // gene 同源区段特征
    for g in &r.def.genes {
        let g0 = origin + (g.start - r.def.start);
        let g1 = origin + (g.end - r.def.start);
        let a0 = g0.max(lo);
        let a1 = g1.min(hi);
        if a1 <= a0 {
            continue;
        }
        let mut covered = 0usize;
        let mut ident_num = 0usize;
        let mut ident_den = 0usize;
        for p in a0..a1 {
            let b = seq[p as usize];
            if b == b'N' {
                continue;
            }
            covered += 1;
            let refp = (p - origin + r.def.start) as usize;
            if refp < refseq.len() {
                let rb = refseq[refp].to_ascii_uppercase();
                if matches!(rb, b'A' | b'C' | b'G' | b'T') {
                    ident_den += 1;
                    if b == rb {
                        ident_num += 1;
                    }
                }
            }
        }
        let len = (a1 - a0) as f64;
        let frac = covered as f64 / len;
        let ident = if ident_den > 0 {
            ident_num as f64 / ident_den as f64
        } else {
            0.0
        };
        let status = if covered == 0 {
            "missing"
        } else if frac >= 0.9 {
            "full"
        } else {
            "partial"
        };
        let base_id = gff_attr(&g.name);
        let cnt = used_ids.entry(base_id.clone()).or_insert(0);
        *cnt += 1;
        let id = if *cnt == 1 {
            base_id
        } else {
            format!("{}_{}", base_id, *cnt)
        };
        let xsp_bp = dup
            .and_then(|d| d.xfilled.get(&(region_idx, g.name.clone())))
            .copied()
            .unwrap_or(0);
        let xsp_attr = if xsp_bp > 0 {
            format!(";xspecies_bp={xsp_bp}")
        } else {
            String::new()
        };
        writeln!(
            w,
            "{}\treseq\tgene\t{}\t{}\t.\t{}\t.\tID={};Name={};ref={}:{}-{};region=TARGET_{};gene_len={};extracted={};covered_frac={:.3};ident={:.4};status={}{}",
            pseudo_name,
            a0 + 1,
            a1,
            match g.strand {
                '+' => '+',
                '-' => '-',
                _ => '.',
            },
            id,
            id,
            gff_attr(seqid),
            g.start + 1,
            g.end,
            region_idx + 1,
            g.end - g.start,
            covered,
            frac,
            ident,
            status,
            xsp_attr
        )?;
        stats.genes += 1;
        match status {
            "full" => stats.genes_full += 1,
            "partial" => stats.genes_partial += 1,
            _ => stats.genes_missing += 1,
        }
    }
    Ok(())
}

/// 输出伪染色体 FASTA + 类 GFF3（基因同源区段与 contig 来源）。
pub fn write_pseudo(
    fa_path: &Path,
    gff_path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    mode: PseudoMode,
    pad: usize,
) -> std::io::Result<PseudoStats> {
    let plan: Vec<Vec<&TargetPlacement>> = res
        .regions
        .iter()
        .map(|r| r.placements.iter().collect())
        .collect();
    let fill_regions = res.stats.gap_fill || res.stats.local_asm;
    // pan 模式：xspecies 借来的碱基只填 N，未开 fill-gaps/local-assemble 时
    // 不经 fill_pseudo_from_region；这里显式同步进 pseudo，使 regions/genes/
    // manifest/pseudo 四套输出一致。非 pan 或未发生 xspecies 填充时为空表，
    // 输出与旧行为逐字节相同。
    let fill_xspecies = !fill_regions && res.dup.as_ref().is_some_and(|d| !d.xfill_pos.is_empty());
    write_pseudo_plan(
        fa_path,
        gff_path,
        res,
        refs,
        contigs,
        mode,
        pad,
        &plan,
        "PSEUDO",
        fill_regions,
        fill_xspecies,
    )
}

/// 用被 purge 的等位片段生成"第二套等位"伪染色体（坐标与 primary 相同）。
///
/// 注意：各 locus 的 primary/alt 是独立选择的，因此这不是一条经过定相的
/// 单倍型，而是"每个基因区另一个等位"的集合，适合基因层面比较。
pub fn write_pseudo_alt(
    fa_path: &Path,
    gff_path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    mode: PseudoMode,
    pad: usize,
) -> std::io::Result<PseudoStats> {
    let mut plan: Vec<Vec<&TargetPlacement>> = vec![Vec::new(); res.regions.len()];
    for pp in &res.purge.purged {
        plan[pp.region].push(&pp.placement);
    }
    write_pseudo_plan(
        fa_path,
        gff_path,
        res,
        refs,
        contigs,
        mode,
        pad,
        &plan,
        "PSEUDO_ALT",
        // 第二套等位只应包含被 purge 的另一条 contig，不能混入 region 共识。
        false,
        false,
    )
}

#[allow(clippy::too_many_arguments)]
fn write_pseudo_plan(
    fa_path: &Path,
    gff_path: &Path,
    res: &TargetResult,
    refs: &[RefRecord],
    contigs: &[Unitig],
    mode: PseudoMode,
    pad: usize,
    plan: &[Vec<&TargetPlacement>],
    name_prefix: &str,
    fill_regions: bool,
    fill_xspecies: bool,
) -> std::io::Result<PseudoStats> {
    let mut fa = BufWriter::with_capacity(1 << 20, File::create(fa_path)?);
    let mut gff = BufWriter::with_capacity(1 << 20, File::create(gff_path)?);
    writeln!(gff, "##gff-version 3")?;
    writeln!(
        gff,
        "# reseq pseudo-genome set={} mode={} pad={}；坐标 = 参考坐标 + {}（region 模式为 region 内坐标 + {}）",
        name_prefix,
        mode.as_str(),
        pad,
        pad,
        pad
    )?;
    let mut stats = PseudoStats::default();
    let mut used_ids: FxHashMap<String, usize> = FxHashMap::default();

    let write_record = |w: &mut BufWriter<File>,
                        name: &str,
                        seq: &[u8],
                        si: usize,
                        nreg: usize|
     -> std::io::Result<()> {
        writeln!(
            w,
            ">{} mode={} ref={} regions={} length={} pad={}",
            name,
            mode.as_str(),
            gff_attr(&refs[si].accession),
            nreg,
            seq.len(),
            pad
        )?;
        for chunk in seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
        Ok(())
    };

    match mode {
        PseudoMode::Region => {
            // 画布绘制（memcpy + revcomp 主导）按 region 并行；写出与 ID 编号
            // 仍在顺序循环里，输出与串行版逐字节一致。
            let built: Vec<(Vec<u8>, Vec<&TargetPlacement>)> = (0..res.regions.len())
                .into_par_iter()
                .map(|ri| {
                    let r = &res.regions[ri];
                    let rlen = (r.def.end - r.def.start).max(0) as usize;
                    let mut seq = vec![b'N'; pad + rlen + pad];
                    let origin = pad as i64;
                    let lo = pad as i64;
                    let hi = (pad + rlen) as i64;
                    let mut pls: Vec<&TargetPlacement> = plan[ri].clone();
                    pls.sort_by_key(|p| {
                        (source_rank(p.source), std::cmp::Reverse(p.anchors), p.start)
                    });
                    for pl in &pls {
                        paint_placement(&mut seq, origin, lo, hi, pl, &contigs[pl.contig]);
                    }
                    if fill_regions {
                        fill_pseudo_from_region(&mut seq, origin, lo, hi, r);
                    } else if fill_xspecies {
                        fill_pseudo_xspecies(&mut seq, origin, lo, hi, r, res.dup.as_ref(), ri);
                    }
                    (seq, pls)
                })
                .collect();
            for (ri, (seq, pls)) in built.iter().enumerate() {
                let r = &res.regions[ri];
                let name = format!("{}_TARGET_{}", name_prefix, ri + 1);
                let origin = pad as i64;
                let lo = pad as i64;
                // 与原串行一致：hi = region 右边界 = pad+rlen = 画布全长 - pad
                let hi = (seq.len() - pad) as i64;
                write_record(&mut fa, &name, seq, r.def.seqid_idx, 1)?;
                writeln!(gff, "##sequence-region {} 1 {}", name, seq.len())?;
                emit_pseudo_features(
                    &mut gff,
                    &name,
                    ri,
                    r,
                    refs,
                    seq,
                    origin,
                    lo,
                    hi,
                    pls,
                    res.dup.as_ref(),
                    &mut used_ids,
                    &mut stats,
                )?;
                stats.records += 1;
                stats.total_bp += seq.len() as u64;
            }
        }
        PseudoMode::Chrom => {
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); refs.len()];
            for (ri, r) in res.regions.iter().enumerate() {
                groups[r.def.seqid_idx].push(ri);
            }
            // 每条记录一张画布：并行绘制，串行写出（ID 编号依赖记录序）。
            let built: Vec<Option<(String, Vec<u8>, Vec<(usize, Vec<&TargetPlacement>)>)>> = (0..refs.len())
                .into_par_iter()
                .map(|si| {
                    let ris = &groups[si];
                    if ris.is_empty() {
                        return None;
                    }
                    let ref_len = refs[si].seq.len();
                    let mut seq = vec![b'N'; pad + ref_len + pad];
                    let lo = pad as i64;
                    let hi = (pad + ref_len) as i64;
                    let mut inner: Vec<(usize, Vec<&TargetPlacement>)> = Vec::with_capacity(ris.len());
                    for &ri in ris {
                        let r = &res.regions[ri];
                        let origin = pad as i64 + r.def.start;
                        let mut pls: Vec<&TargetPlacement> = plan[ri].clone();
                        pls.sort_by_key(|p| {
                            (source_rank(p.source), std::cmp::Reverse(p.anchors), p.start)
                        });
                        for pl in &pls {
                            paint_placement(&mut seq, origin, lo, hi, pl, &contigs[pl.contig]);
                        }
                        if fill_regions {
                            fill_pseudo_from_region(&mut seq, origin, lo, hi, r);
                        } else if fill_xspecies {
                            fill_pseudo_xspecies(&mut seq, origin, lo, hi, r, res.dup.as_ref(), ri);
                        }
                        inner.push((ri, pls));
                    }
                    let name = format!("{}_{}", name_prefix, sanitize_id(&refs[si].accession));
                    Some((name, seq, inner))
                })
                .collect();
            for (si, b) in built.into_iter().enumerate() {
                let Some((name, seq, inner)) = b else { continue };
                let lo = pad as i64;
                let hi = (pad + refs[si].seq.len()) as i64;
                write_record(&mut fa, &name, &seq, si, groups[si].len())?;
                writeln!(gff, "##sequence-region {} 1 {}", name, seq.len())?;
                for (ri, pls) in &inner {
                    let r = &res.regions[*ri];
                    let origin = pad as i64 + r.def.start;
                    emit_pseudo_features(
                        &mut gff,
                        &name,
                        *ri,
                        r,
                        refs,
                        &seq,
                        origin,
                        lo,
                        hi,
                        pls,
                        res.dup.as_ref(),
                        &mut used_ids,
                        &mut stats,
                    )?;
                }
                stats.records += 1;
                stats.total_bp += seq.len() as u64;
            }
        }
    }
    fa.flush()?;
    gff.flush()?;
    Ok(stats)
}

pub fn summary_json(res: &TargetResult, p: &TargetParams) -> String {
    let s = &res.stats;
    let frac = if s.total_region_bp == 0 {
        0.0
    } else {
        s.covered_bp as f64 / s.total_region_bp as f64
    };
    let mut text = format!(
        concat!(
            "{{\n",
            "  \"seed_k\": {seed_k},\n",
            "  \"flank\": {flank},\n",
            "  \"min_anchors\": {min_anchors},\n",
            "  \"protein_k\": {protein_k},\n",
            "  \"num_regions\": {num_regions},\n",
            "  \"regions_with_contigs\": {with_contigs},\n",
            "  \"missing_regions\": {missing},\n",
            "  \"total_region_bp\": {total_bp},\n",
            "  \"covered_bp\": {covered_bp},\n",
            "  \"covered_fraction\": {frac:.4},\n",
            "  \"placements\": {placements},\n",
            "  \"contigs_placed\": {contigs_placed},\n",
            "  \"dna_placements\": {dna},\n",
            "  \"protein_placements\": {protein},\n",
            "  \"pe_placements\": {pe},\n",
            "  \"cds_used\": {cds_used},\n",
            "  \"genes_skipped_unknown_seqid\": {skipped},\n",
            "  \"purge_alleles\": {purge_alleles},\n",
            "  \"allele_min_identity\": {allele_identity:.4},\n",
            "  \"allele_min_overlap\": {allele_overlap:.4},\n",
            "  \"allele_groups\": {allele_groups},\n",
            "  \"purged_placements\": {purged_placements},\n",
            "  \"purged_contigs\": {purged_contigs},\n",
            "  \"purged_bp\": {purged_bp},\n",
            "  \"het_sites\": {het_sites},\n",
            "  \"novel_rescue\": {novel_rescue},\n",
            "  \"novel_pe\": {novel_pe},\n",
            "  \"novel_orf\": {novel_orf},\n",
            "  \"novel_bp\": {novel_bp},\n",
            "  \"novel_groups\": {novel_groups},\n",
            "  \"novel_alt_contigs\": {novel_alt_contigs},\n",
            "  \"novel_alt_bp\": {novel_alt_bp},\n",
            "  \"gap_fill\": {gap_fill},\n",
            "  \"gap_fill_reads\": {gap_fill_reads},\n",
            "  \"gap_fill_anchored\": {gap_fill_anchored},\n",
            "  \"gap_fill_positions\": {gap_fill_positions},\n",
            "  \"gap_fill_regions\": {gap_fill_regions},\n",
            "  \"local_asm\": {local_asm},\n",
            "  \"local_asm_reads\": {local_asm_reads},\n",
            "  \"local_asm_contigs\": {local_asm_contigs},\n",
            "  \"local_asm_contig_bp\": {local_asm_contig_bp},\n",
            "  \"local_asm_positions\": {local_asm_positions},\n",
            "  \"local_asm_regions\": {local_asm_regions}\n",
            "}}\n"
        ),
        seed_k = p.seed_k,
        flank = p.flank,
        min_anchors = p.min_anchors,
        protein_k = p.protein_k,
        num_regions = s.num_regions,
        with_contigs = s.regions_with_contigs,
        missing = s.missing_regions,
        total_bp = s.total_region_bp,
        covered_bp = s.covered_bp,
        frac = frac,
        placements = s.placements,
        contigs_placed = s.contigs_placed,
        dna = s.dna_placements,
        protein = s.protein_placements,
        pe = s.pe_placements,
        cds_used = s.cds_used,
        skipped = s.genes_skipped_unknown_seqid,
        purge_alleles = p.purge_alleles,
        allele_identity = p.allele_min_identity,
        allele_overlap = p.allele_min_overlap,
        allele_groups = s.allele_groups,
        purged_placements = s.purged_placements,
        purged_contigs = s.purged_contigs,
        purged_bp = s.purged_bp,
        het_sites = s.het_sites,
        novel_rescue = p.novel_rescue,
        novel_pe = s.novel_pe,
        novel_orf = s.novel_orf,
        novel_bp = s.novel_bp,
        novel_groups = s.novel_groups,
        novel_alt_contigs = s.novel_alt_contigs,
        novel_alt_bp = s.novel_alt_bp,
        gap_fill = s.gap_fill,
        gap_fill_reads = s.gap_fill_reads,
        gap_fill_anchored = s.gap_fill_anchored,
        gap_fill_positions = s.gap_fill_positions,
        gap_fill_regions = s.gap_fill_regions,
        local_asm = s.local_asm,
        local_asm_reads = s.local_asm_reads,
        local_asm_contigs = s.local_asm_contigs,
        local_asm_contig_bp = s.local_asm_contig_bp,
        local_asm_positions = s.local_asm_positions,
        local_asm_regions = s.local_asm_regions
    );
    // --dup-groups 启用时追加 gang 记账（默认路径 JSON 不变）
    if let Some(ann) = &res.dup {
        let block = format!(
            concat!(
                ",\n",
                "  \"dup_groups_applied\": {applied},\n",
                "  \"dup_regions_in\": {r_in},\n",
                "  \"dup_regions_out\": {r_out},\n",
                "  \"dup_absorbed_regions\": {absb},\n",
                "  \"dup_unresolved_members\": {unres},\n",
                "  \"dup_backfill_genes\": {bf_genes},\n",
                "  \"dup_backfill_bp\": {bf_bp},\n",
                "  \"dup_purge_exempt_pairs\": {exempt},\n",
                "  \"dup_xspecies_genes\": {xg},\n",
                "  \"dup_xspecies_bp\": {xbp},\n",
                "  \"dup_hap_members\": {nhap}\n"
            ),
            applied = ann.merge.groups_applied,
            r_in = ann.merge.regions_in,
            r_out = ann.merge.regions_out,
            absb = ann.merge.absorbed_regions,
            unres = ann.unresolved_members,
            bf_genes = ann.filled.genes_filled,
            bf_bp = ann.filled.filled_bp,
            exempt = ann.purge_exempt,
            xg = ann.xfilled.len(),
            xbp = ann.xfill_stat.filled_bp,
            nhap = ann.hap.len(),
        );
        if let Some(close) = text.rfind("}\n") {
            text.insert_str(close, &block);
        }
    }
    // --spliced 启用时追加通道记账（默认路径 JSON 不变）
    if p.spliced.is_some() {
        let block = format!(
            concat!(
                ",\n",
                "  \"spliced_placements\": {pl},\n",
                "  \"spliced_contigs\": {cg},\n",
                "  \"spliced_queries\": {q},\n",
                "  \"spliced_no_cs\": {nc}\n"
            ),
            pl = s.spliced_placements,
            cg = s.spliced_contigs,
            q = s.spliced_queries,
            nc = s.spliced_no_cs,
        );
        if let Some(close) = text.rfind("}\n") {
            text.insert_str(close, &block);
        }
    }
    // G4 画布裁剪记账（空集零痕迹：默认/非裁剪路径 JSON 逐字节不变）
    if !res.pruned_genes.is_empty() {
        let block = format!(",\n  \"pruned_regions\": {}\n", res.pruned_genes.len());
        if let Some(close) = text.rfind("}\n") {
            text.insert_str(close, &block);
        }
    }
    // G6 purge 熔断记账（不触顶零痕迹：默认轨 JSON 逐字节不变）
    if s.purge_aborted_regions > 0 {
        let block = format!(
            ",\n  \"purge_aborted_regions\": {r},\n  \"purge_aborted_placements\": {p}\n",
            r = s.purge_aborted_regions,
            p = s.purge_aborted_placements
        );
        if let Some(close) = text.rfind("}\n") {
            text.insert_str(close, &block);
        }
    }
    // --pan-graph-assist 延迟裁决逐画布记账（assist 关闭时 expect_copies=None
    // → 零痕迹，默认轨 JSON 逐字节不变）
    if p.expect_copies.is_some() {
        let block = format!(
            concat!(
                ",\n",
                "  \"pan_problem_regions\": {pr},\n",
                "  \"pan_rescue_placements\": {pl},\n",
                "  \"pan_rescue_bp\": {bp},\n",
                "  \"pan_rescue_regions\": {rg}\n"
            ),
            pr = s.pan_problem_regions,
            pl = s.pan_rescue_placements,
            bp = s.pan_rescue_bp,
            rg = s.pan_rescue_regions,
        );
        if let Some(close) = text.rfind("}\n") {
            text.insert_str(close, &block);
        }
    }
    text
}

// ---------------------------------------------------------------------------
// 测试
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed;
        move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x >> 33
        }
    }

    fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = lcg(seed);
        (0..n).map(|_| b"ACGT"[rng() as usize % 4]).collect()
    }

    fn mk(seq: Vec<u8>) -> Unitig {
        Unitig {
            seq,
            cov_min: 10,
            cov_mean: 10.0,
            cov_max: 10,
            n_kmers: 0,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        }
    }

    /// 随机 sense codon 序列：无内部终止子，8-mer 复杂度高，适合测 novel 分组。
    fn sense_cds(ncodons: usize, seed: u64) -> Vec<u8> {
        let mut codons: Vec<[u8; 3]> = Vec::new();
        for x in 0..64u8 {
            let c = [
                b"ACGT"[(x >> 4) as usize],
                b"ACGT"[((x >> 2) & 3) as usize],
                b"ACGT"[(x & 3) as usize],
            ];
            if !matches!(&c, b"TAA" | b"TAG" | b"TGA") {
                codons.push(c);
            }
        }
        let mut rng = lcg(seed);
        let mut seq = Vec::with_capacity(ncodons * 3);
        for _ in 0..ncodons {
            seq.extend_from_slice(&codons[rng() as usize % codons.len()]);
        }
        seq
    }

    #[test]
    fn gff_parse_and_region_merge() {
        let dir = std::env::temp_dir().join(format!("reseq_target_gff_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let gff = dir.join("a.gff3");
        std::fs::write(
            &gff,
            concat!(
                "##gff-version 3\n",
                "chr1\tx\tgene\t1001\t2000\t.\t+\t.\tID=gene1;Name=G1\n",
                "chr1\tx\tgene\t1500\t2500\t.\t-\t.\tID=gene2;Name=G2\n",
                "chr1\tx\tgene\t9001\t9500\t.\t+\t.\tID=gene3;Name=G3\n",
                "chrX\tx\tgene\t10\t100\t.\t+\t.\tID=geneX;Name=GX\n"
            ),
        )
        .unwrap();
        let genes = parse_gff(&gff).unwrap();
        assert_eq!(genes.len(), 4);
        assert_eq!(genes[0].start, 1000);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: vec![b'A'; 10_000],
        }];
        let (regions, skipped) = build_regions(&genes, &refs, 500);
        assert_eq!(skipped, 1); // chrX 不在参考中
        assert_eq!(regions.len(), 2);
        assert_eq!(regions[0].genes.len(), 2); // G1/G2 扩展后重叠合并
        assert_eq!(regions[0].start, 500);
        assert_eq!(regions[1].start, 8500);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn gff_parse_rejects_bad_coordinates() {
        let dir = std::env::temp_dir().join(format!("reseq_target_gff_bad_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let gff = dir.join("bad.gff3");
        std::fs::write(
            &gff,
            "chr1\tx\tgene\t0\t100\t.\t+\t.\tID=g1\n",
        )
        .unwrap();
        assert!(parse_gff(&gff).is_err());
        std::fs::write(
            &gff,
            "chr1\tx\tgene\tabc\t100\t.\t+\t.\tID=g1\n",
        )
        .unwrap();
        assert!(parse_gff(&gff).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn projection_recovers_region_and_flips() {
        let refseq = rand_seq(6000, 21);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 1000,
            end: 4000,
            genes: vec![Gene {
                seqid: "chr1".into(),
                start: 1500,
                end: 3500,
                name: "G1".into(),
                strand: '+',
            }],
        };
        let contigs = vec![
            mk(refseq[1000..2500].to_vec()),
            mk(revcomp_seq(&refseq[2501..4000])),
        ];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets(&contigs, &refs, vec![region], &p).unwrap();
        assert_eq!(res.regions.len(), 1);
        let r = &res.regions[0];
        assert_eq!(r.placements.len(), 2);
        assert!(r.placements.iter().any(|x| x.flip));
        assert!(r.covered > 2900, "covered={}", r.covered);
        // 缺口 1 bp 为 N，其余与参考一致
        let mut n = 0;
        for (i, &b) in r.seq.iter().enumerate() {
            if b == b'N' {
                n += 1;
            } else {
                assert_eq!(b, refseq[1000 + i], "位置 {i}");
            }
        }
        assert_eq!(n, 1);
    }

    #[test]
    fn allelic_contigs_purged_to_primary() {
        let refseq = rand_seq(6000, 23);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 1000,
            end: 4000,
            genes: vec![],
        };
        let mut hap_a = refseq[1000..4000].to_vec();
        let mut hap_b = hap_a.clone();
        hap_a[500] = if hap_a[500] == b'A' { b'C' } else { b'A' };
        hap_b[1500] = if hap_b[1500] == b'A' { b'C' } else { b'A' };
        let contigs = vec![mk(hap_a.clone()), mk(hap_b.clone())];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets(&contigs, &refs, vec![region], &p).unwrap();

        assert_eq!(res.stats.allele_groups, 1, "{:?}", res.stats);
        assert_eq!(res.stats.purged_placements, 1);
        assert_eq!(res.stats.het_sites, 2);
        assert_eq!(res.purge.purged.len(), 1);
        assert_eq!(res.regions[0].placements.len(), 1, "alt must be removed");
        assert_eq!(res.regions[0].placements[0].contig, 0);
        // primary 是 hap_a：仅它的 1 个 SNP 与参考不同，且该位点不再被 50/50 投票填 N
        let diff = res.regions[0]
            .seq
            .iter()
            .enumerate()
            .filter(|(i, &b)| b != b'N' && b != refseq[1000 + i])
            .count();
        assert_eq!(diff, 1);
        assert_eq!(res.regions[0].covered, 3000);
    }

    #[test]
    fn divergent_contig_keeps_sample_bases() {
        let refseq = rand_seq(4000, 22);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 500,
            end: 3500,
            genes: vec![],
        };
        let mut sample = refseq[500..3500].to_vec();
        // 2% 替换，模拟近缘种
        for i in (0..sample.len()).step_by(50) {
            sample[i] = if sample[i] == b'A' { b'C' } else { b'A' };
        }
        let contigs = vec![mk(sample.clone())];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets(&contigs, &refs, vec![region], &p).unwrap();
        let r = &res.regions[0];
        assert_eq!(r.placements.len(), 1);
        let mut diff = 0;
        for (i, &b) in r.seq.iter().enumerate() {
            if b != b'N' && b != refseq[500 + i] {
                diff += 1;
            }
        }
        assert!(diff > 30, "diff={diff}");
        assert_eq!(r.covered, sample.len() as u64);
    }

    #[test]
    fn pseudo_chrom_and_region_layout() {
        let refseq = rand_seq(6000, 71);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 1000,
            end: 4000,
            genes: vec![Gene {
                seqid: "chr1".into(),
                start: 1500,
                end: 2500,
                name: "G1".into(),
                strand: '+',
            }],
        };
        let contigs = vec![
            mk(refseq[1000..2000].to_vec()),
            mk(revcomp_seq(&refseq[2001..3500])),
        ];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets(&contigs, &refs, vec![region], &p).unwrap();

        let dir = std::env::temp_dir().join(format!("reseq_pseudo_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        // chrom 模式：坐标 = 参考坐标 + pad
        let fa = dir.join("chrom.fa");
        let gff = dir.join("chrom.gff3");
        let st = write_pseudo(&fa, &gff, &res, &refs, &contigs, PseudoMode::Chrom, 50).unwrap();
        assert_eq!(st.records, 1);
        let text = std::fs::read_to_string(&fa).unwrap();
        let seq: Vec<u8> = text
            .lines()
            .skip(1)
            .flat_map(|l| l.trim().bytes())
            .collect();
        assert_eq!(seq.len(), 6000 + 100);
        assert!(seq[..50].iter().all(|&b| b == b'N'));
        assert!(seq[6050..].iter().all(|&b| b == b'N'));
        assert_eq!(seq[50 + 1000], refseq[1000]);
        let mut g = std::fs::read_to_string(&gff).unwrap();
        assert_eq!(
            g.matches("\tgene\t").count(),
            1,
            "gene feature expected: {g}"
        );
        assert!(g.contains("ID=G1"));
        assert!(g.contains("\tgene\t1551\t2550\t"), "gene coords: {g}");
        assert!(g.contains("status=full"), "{g}");
        assert_eq!(g.matches("\tcontig\t").count(), 2);

        // region 模式：坐标 = region 内坐标 + pad
        let fa2 = dir.join("region.fa");
        let gff2 = dir.join("region.gff3");
        let st2 = write_pseudo(&fa2, &gff2, &res, &refs, &contigs, PseudoMode::Region, 50).unwrap();
        assert_eq!(st2.records, 1);
        let text2 = std::fs::read_to_string(&fa2).unwrap();
        assert!(text2.starts_with(">PSEUDO_TARGET_1 "));
        let seq2: Vec<u8> = text2
            .lines()
            .skip(1)
            .flat_map(|l| l.trim().bytes())
            .collect();
        assert_eq!(seq2.len(), 3000 + 100);
        assert_eq!(seq2[50], refseq[1000]);
        g = std::fs::read_to_string(&gff2).unwrap();
        assert!(g.contains("\tgene\t551\t1550\t"), "gene coords: {g}");

        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn ambiguous_repeat_is_rejected() {
        let unit = rand_seq(300, 23);
        let mut refseq = unit.clone();
        refseq.extend(rand_seq(1000, 24));
        refseq.extend_from_slice(&unit);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq,
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: (300 + 1000 + 300) as i64,
            genes: vec![],
        };
        let contigs = vec![mk(unit)];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets(&contigs, &refs, vec![region], &p).unwrap();
        assert_eq!(res.regions[0].placements.len(), 0, "重复拷贝应因歧义被拒绝");
    }

    fn rand_coding(n_codons: usize, seed: u64) -> Vec<u8> {
        use crate::protein::codon_aa;
        let mut rng = lcg(seed);
        let mut out = Vec::with_capacity(n_codons * 3);
        for _ in 0..n_codons {
            loop {
                let c = [
                    b"ACGT"[rng() as usize % 4],
                    b"ACGT"[rng() as usize % 4],
                    b"ACGT"[rng() as usize % 4],
                ];
                if codon_aa(&c) < 20 {
                    out.extend_from_slice(&c);
                    break;
                }
            }
        }
        out
    }

    #[test]
    fn protein_anchors_when_dna_index_fails() {
        use crate::protein::codon_aa;
        let mut refseq = rand_seq(800, 51);
        let cds0 = refseq.len();
        refseq.extend_from_slice(&rand_coding(150, 52));
        let cds1 = refseq.len();
        refseq.extend_from_slice(&rand_seq(800, 53));
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: (cds0 - 200) as i64,
            end: (cds1 + 200) as i64,
            genes: vec![],
        };
        // 每个密码子第三位换成同义碱基：DNA k-mer 全部失配，肽段不变
        let mut sample = refseq[cds0..cds1].to_vec();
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
        let cds = vec![Cds {
            seqid: "chr1".into(),
            start: cds0 as i64,
            end: cds1 as i64,
            minus: false,
            phase: 0,
            parent: "g1".into(),
        }];
        let contigs = vec![mk(sample)];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets_with_links(&contigs, &refs, vec![region], &cds, &[], &p, None).unwrap();
        let r = &res.regions[0];
        assert_eq!(res.stats.dna_placements, 0, "DNA 锚定应失败");
        assert_eq!(res.stats.protein_placements, 1);
        assert_eq!(r.placements.len(), 1);
        assert_eq!(r.placements[0].source, PlacementSource::Protein);
        assert_eq!(r.placements[0].start, 200);
        assert!(!r.placements[0].flip);
        assert_eq!(r.covered, (cds1 - cds0) as u64);
    }

    #[test]
    fn pe_link_recruits_unplaced_neighbour() {
        // 结构: unique1(1000) + R(300) + unique2(1000) + R(300) + unique3(1000)
        // a 覆盖第一个 unique1+部分 R（DNA 可锚定）；b 是纯 R（参考中有两份，
        // 唯一 k-mer 全部失效，DNA 拒绝），只能靠 PE 链接 + 参考坐标校正招募。
        let u1 = rand_seq(1000, 61);
        let r = rand_seq(300, 62);
        let u2 = rand_seq(1000, 63);
        let u3 = rand_seq(1000, 64);
        let mut refseq = u1.clone();
        refseq.extend_from_slice(&r);
        refseq.extend_from_slice(&u2);
        refseq.extend_from_slice(&r);
        refseq.extend_from_slice(&u3);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: refseq.len() as i64,
            genes: vec![],
        };
        let a = mk(refseq[..1400].to_vec());
        let b = mk(r.clone());
        // 真实 b 起点 = 1000+300+1000 = 2300；链接 gap 故意偏 37 bp
        let links = vec![ScaffoldLink {
            c1: 0,
            flip1: false,
            c2: 1,
            flip2: false,
            gap: 937,
            support: 7,
        }];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets_with_links(&[a, b.clone()], &refs, vec![region], &[], &links, &p, None).unwrap();
        let reg = &res.regions[0];
        assert_eq!(res.stats.dna_placements, 1);
        assert_eq!(res.stats.pe_placements, 1, "PE 招募应通过参考坐标校正");
        let pe = reg
            .placements
            .iter()
            .find(|x| x.source == PlacementSource::Pe)
            .expect("PE 招募");
        assert_eq!(pe.contig, 1);
        assert_eq!(pe.start, 2300, "起点应被校正到第二份 R");
        assert!(!pe.flip);
        assert!(pe.anchors > 200);
        // 招募段确实参与了投影（该区间非 N）
        assert_eq!(reg.seq[2300 + 10], b.seq[10]);
    }

    #[test]
    fn orf_length_counts_stop_free_stretch_both_strands() {
        // 正向 ATG AAA TAA → 2 个密码子；反向互补 TTA TTT CAT → 3 个
        assert_eq!(longest_orf_aa(b"ATGAAATAA"), 3);
        assert_eq!(longest_orf_aa(&vec![b'A'; 300]), 100);
        assert_eq!(longest_orf_aa(b"TAATAG"), 2);
    }

    #[test]
    fn novel_pe_link_recruits_without_reference_homology() {
        // a 可被 DNA 锚定；b 是参考里没有的 400 bp 片段，只能靠两条 PE 链接定位。
        let refseq = rand_seq(2000, 71);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: refseq.len() as i64,
            genes: vec![],
        };
        let a = mk(refseq[..1000].to_vec());
        let b = mk(rand_seq(400, 72));
        let links = vec![
            ScaffoldLink {
                c1: 0,
                flip1: false,
                c2: 1,
                flip2: false,
                gap: 0,
                support: 5,
            },
            ScaffoldLink {
                c1: 0,
                flip1: false,
                c2: 1,
                flip2: false,
                gap: 0,
                support: 4,
            },
        ];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        p.novel_min_len = 100;
        p.novel_min_orf_aa = 0;
        let res = extract_targets_with_links(&[a, b], &refs, vec![region], &[], &links, &p, None).unwrap();
        assert_eq!(res.stats.dna_placements, 1);
        assert_eq!(res.stats.pe_placements, 0, "不应冒充参考同源 PE 招募");
        assert_eq!(res.stats.novel_pe, 1);
        assert_eq!(res.novel.len(), 1);
        assert_eq!(res.novel[0].contig, 1);
        assert_eq!(res.novel[0].region, Some(0));
        assert_eq!(res.novel[0].source, PlacementSource::PeNovel);
        // 主投影不包含该 contig
        assert!(res.regions[0].placements.iter().all(|x| x.contig != 1));
    }

    #[test]
    fn novel_orf_channel_outputs_unplaced_coding_contig() {
        let refseq = rand_seq(2000, 81);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: refseq.len() as i64,
            genes: vec![],
        };
        // 300 bp 无终止密码子（AAA 串）→ 100 aa，且不是参考序列
        let b = mk(vec![b'A'; 300]);
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        p.novel_min_len = 200;
        p.novel_min_orf_aa = 90;
        let res = extract_targets_with_links(&[b], &refs, vec![region], &[], &[], &p, None).unwrap();
        assert_eq!(res.stats.novel_orf, 1);
        assert_eq!(res.novel[0].contig, 0);
        assert_eq!(res.novel[0].region, None);
        assert!(res.novel[0].orf_aa >= 90);
    }

    #[test]
    fn novel_orf_alt_is_grouped_out_of_main_output() {
        let refseq = rand_seq(2000, 83);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let region = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: refseq.len() as i64,
            genes: vec![],
        };
        let a = sense_cds(300, 84);
        let mut b = a.clone();
        // 末位密码子改一个碱基，ORF 仍约 99 aa，序列一致性 >99%。
        let last = b.len() - 3;
        b[last] = if b[last] == b'A' { b'C' } else { b'A' };
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        p.novel_min_len = 200;
        p.novel_min_orf_aa = 90;
        let res = extract_targets_with_links(&[mk(a), mk(b)], &refs, vec![region], &[], &[], &p, None).unwrap();
        assert_eq!(res.stats.novel_orf, 1);
        assert_eq!(res.novel.len(), 1, "main novel must keep primary only");
        assert_eq!(res.novel_alt.len(), 1, "alt must be split out");
        assert_eq!(res.stats.novel_groups, 1);
        assert_eq!(res.stats.novel_alt_contigs, 1);
        assert_eq!(res.novel[0].contig, 0);
        assert_eq!(res.novel_alt[0].contig, 1);
        let a = res.novel_alt[0].allele.as_ref().unwrap();
        assert_eq!(a.group, 1);
        assert_eq!(a.primary_contig, Some(0));
        assert!(a.identity > 0.99);
        assert!(!a.reverse);
    }

    // ---- D2: gang 合并与堆回 ----

    fn gene(seqid: &str, s: i64, e: i64, name: &str, strand: char) -> Gene {
        Gene {
            seqid: seqid.into(),
            start: s,
            end: e,
            name: name.into(),
            strand,
        }
    }

    fn dgroup(id: usize, seqid: &str, members: &[&str]) -> crate::dupscan::DupGroup {
        crate::dupscan::DupGroup {
            id,
            seqid: seqid.into(),
            lo: 0,
            hi: 1,
            class: crate::dupscan::DupClass::Tandem,
            members: members.iter().map(|s| s.to_string()).collect(),
            min_sim: 0.9,
        }
    }

    /// gA/gB 两个拷贝 + 中间邻居 gX：凸包吸收邻居 → 单画布域。
    #[test]
    fn gang_merge_absorbs_interposing_region() {
        let refs = vec![RefRecord {
            accession: "c".into(),
            seq: rand_seq(30_000, 42),
        }];
        let genes = vec![
            gene("c", 1000, 3000, "gA", '+'),
            gene("c", 6000, 7000, "gX", '+'),
            gene("c", 12000, 14000, "gB", '+'),
        ];
        let (regions, _) = build_regions(&genes, &refs, 1000);
        assert_eq!(regions.len(), 3);
        let (out, ann) = merge_gang_regions(&regions, &[dgroup(0, "c", &["gA", "gB"])], &refs);
        assert_eq!(out.len(), 1, "gA/gB 凸包 + 吸收 gX region → 单域");
        assert_eq!(out[0].start, 0);
        assert_eq!(out[0].end, 15000);
        assert_eq!(ann.gang_of_region[0], vec!["g0"]);
        assert!(ann.member.contains(&(0, "gA".to_string())));
        assert!(ann.member.contains(&(0, "gB".to_string())));
        assert!(!ann.member.contains(&(0, "gX".to_string())), "邻居不是成员");
        assert_eq!(ann.merge.absorbed_regions, 1);
        assert_eq!(ann.merge.groups_applied, 1);
        assert_eq!(ann.unresolved_members, 0);
        // D3：成员片段以域局部坐标就位（purge 豁免/相位共用）
        assert_eq!(ann.member_slices.get(&(0, "gA".to_string())), Some(&(1000, 3000)));
        assert_eq!(
            ann.member_slices.get(&(0, "gB".to_string())),
            Some(&(12_000, 14_000))
        );
    }

    /// 成员已在同一 region（重叠基因）：region 不变，仅注解。
    #[test]
    fn gang_merge_single_region_only_annotates() {
        let refs = vec![RefRecord {
            accession: "c".into(),
            seq: rand_seq(10_000, 43),
        }];
        let genes = vec![
            gene("c", 1000, 3000, "gA", '+'),
            gene("c", 2500, 4000, "gB", '+'),
        ];
        let (regions, _) = build_regions(&genes, &refs, 1000);
        assert_eq!(regions.len(), 1);
        let (out, ann) = merge_gang_regions(&regions, &[dgroup(5, "c", &["gA", "gB"])], &refs);
        assert_eq!(out.len(), 1);
        assert_eq!((out[0].start, out[0].end), (regions[0].start, regions[0].end));
        assert_eq!(ann.gang_of_region[0], vec!["g5"]);
        assert_eq!(ann.member.len(), 2);
        assert_eq!(ann.merge.absorbed_regions, 0);
    }

    /// 定位不到的成员（seqid/名字不符）计入 unresolved，不影响其它组。
    #[test]
    fn gang_merge_unresolved_members_counted() {
        let refs = vec![RefRecord {
            accession: "c".into(),
            seq: rand_seq(10_000, 44),
        }];
        let genes = vec![
            gene("c", 1000, 3000, "gA", '+'),
            gene("c", 6000, 8000, "gB", '+'),
        ];
        let (regions, _) = build_regions(&genes, &refs, 500);
        let (out, ann) = merge_gang_regions(
            &regions,
            &[dgroup(0, "other_chr", &["gA", "gB"]), dgroup(1, "c", &["gA", "nope"])],
            &refs,
        );
        assert_eq!(ann.unresolved_members, 3, "一组 seqid 缺失 2 + 单成员 miss 1");
        assert_eq!(out.len(), 2, "gA+gB 不同 region 但组被跳过/单 host 不合并");
    }

    fn painted_gang_res(strand_b: char) -> TargetResult {
        // 域 [0,20000)：gA 全画满（ACGT 循环），gB 全 N
        let mut seq = vec![b'N'; 20_000];
        let body: Vec<u8> = (1000..3000u64).map(|i| b"ACGT"[(i % 4) as usize]).collect();
        seq[1000..3000].copy_from_slice(&body);
        seq[1050..1060].copy_from_slice(&vec![b'N'; 10]); // proxy 带 10 个 N 洞
        let mut ann = DupAnnotation::default();
        ann.gang_of_region = vec![vec!["g0".to_string()]];
        ann.member.insert((0, "gA".to_string()));
        ann.member.insert((0, "gB".to_string()));
        TargetResult {
            regions: vec![TargetRegion {
                def: RegionDef {
                    seqid_idx: 0,
                    start: 0,
                    end: 20_000,
                    genes: vec![
                        gene("c", 1000, 3000, "gA", '+'),
                        gene("c", 12_000, 14_000, "gB", strand_b),
                    ],
                },
                seq,
                depth_sum: 0,
                covered: 1990,
                placements: Vec::new(),
            }],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: Some(ann),
            pruned_genes: Vec::new(),
        }
    }

    /// 堆回：proxy 共识 5' 锚定平移到正向兄弟、**只填 N**（proxy 的洞不传染、
    /// 目标位已有直接证据不覆盖）。
    #[test]
    fn gang_backfill_plus_slice_only_fills_n() {
        let mut res = painted_gang_res('+');
        // 目标 5' 第一个碱基已有直接证据 → 必须保留
        res.regions[0].seq[12_000] = b'X';
        let st = gang_backfill(&mut res);
        assert_eq!(st.genes_filled, 1);
        // proxy 非 N 共 1990（洞 1050..1060 在 k∈[50,60)），k=0 撞 X 让位 → 1989
        assert_eq!(st.filled_bp, 1989);
        let r = &res.regions[0];
        for k in 0..2000u64 {
            let got = r.seq[12_000 + k as usize];
            if k == 0 {
                assert_eq!(got, b'X', "已有直接证据不被覆盖");
            } else if (50..60).contains(&k) {
                assert_eq!(got, b'N', "k={k}：proxy 的洞不应传染");
            } else {
                assert_eq!(got, b"ACGT"[(k % 4) as usize], "k={k}");
            }
        }
        let ann = res.dup.as_ref().unwrap();
        assert_eq!(ann.copied.get(&(0, "gB".to_string())), Some(&1989));
        assert_eq!(res.regions[0].covered, 3980, "gA 1990 + gB(1×X + 1989 借来)");
        assert_eq!(res.stats.covered_bp, res.regions[0].covered);
    }

    /// 反向成员按各自 5' 端锚定：平移镜像。
    #[test]
    fn gang_backfill_minus_strand_mirrors() {
        let mut res = painted_gang_res('-');
        let st = gang_backfill(&mut res);
        assert_eq!(st.filled_bp, 1990);
        let r = &res.regions[0];
        for k in 0..2000u64 {
            let got = r.seq[14_000 - 1 - k as usize]; // gB 5' 端 = end-1
            if (50..60).contains(&k) {
                assert_eq!(got, b'N', "k={k}");
            } else {
                assert_eq!(got, b"ACGT"[(k % 4) as usize], "k={k}");
            }
        }
    }

    fn canvas_region(start: i64, end: i64, genes: Vec<Gene>, seq: Vec<u8>) -> TargetRegion {
        let covered = seq.iter().filter(|&&b| b != b'N').count() as u64;
        TargetRegion {
            def: RegionDef {
                seqid_idx: 0,
                start,
                end,
                genes,
            },
            seq,
            depth_sum: 0,
            covered,
            placements: Vec::new(),
        }
    }

    fn painted(len: usize, body: std::ops::Range<i64>, holes: std::ops::Range<i64>) -> Vec<u8> {
        let mut seq = vec![b'N'; len];
        for (i, p) in seq[body.start as usize..body.end as usize]
            .iter_mut()
            .enumerate()
        {
            *p = b"ACGT"[i % 4];
        }
        for p in &mut seq[holes.start as usize..holes.end as usize] {
            *p = b'N';
        }
        seq
    }

    fn xsp_loci() -> Vec<(String, Vec<(usize, String)>)> {
        vec![("L7".to_string(), vec![(0, "dA".to_string()), (1, "rB".to_string())])]
    }

    /// 跨物种堆回：donor 在 sp0 画布（原点 0），receiver 在 sp1 画布（原点 500，
    /// 坐标空间不同）——5' 锚定逐位对齐仍须精确；receiver 侧 annotation 自动补。
    #[test]
    fn xspecies_backfill_plus_fills_receiver() {
        let mut ts = [
            TargetResult {
                regions: vec![canvas_region(0, 20_000, vec![gene("c", 1000, 3000, "dA", '+')],
                    painted(20_000, 1000..3000, 1050..1060))],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
            TargetResult {
                regions: vec![canvas_region(500, 20_500, vec![gene("c", 6000, 8000, "rB", '+')],
                    vec![b'N'; 20_000])],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
        ];
        let sts = xspecies_backfill(&mut ts, &xsp_loci());
        assert_eq!(sts[1].genes_filled, 1);
        assert_eq!(sts[1].filled_bp, 1990, "donor 的 10 碱基洞不传染");
        let r = &ts[1].regions[0];
        for k in 0..2000u64 {
            let got = r.seq[5500 + k as usize]; // 6000 - 500（本画布原点）
            if (50..60).contains(&k) {
                assert_eq!(got, b'N', "k={k}");
            } else {
                assert_eq!(got, b"ACGT"[(k % 4) as usize], "k={k}");
            }
        }
        assert_eq!(r.covered, 1990);
        assert_eq!(ts[1].stats.covered_bp, 1990);
        let ann = ts[1].dup.as_ref().unwrap();
        assert_eq!(ann.xfilled.get(&(0, "rB".to_string())), Some(&1990));
        assert!(ann.member.contains(&(0, "rB".to_string())), "receiver 须进成员集（manifest 出列）");
        assert_eq!(ann.gang_of_region[0], vec!["L7".to_string()]);
        assert_eq!(
            ann.xfill_stat,
            XBackfillStats { genes_filled: 1, filled_bp: 1990, regions_touched: 1 }
        );
        assert!(ts[0].dup.is_none(), "donor 侧不记账");
    }

    /// receiver 为 minus：按其自身 5'（end-1）反向镜像对齐。
    #[test]
    fn xspecies_backfill_minus_receiver_mirrors() {
        let mut ts = [
            TargetResult {
                regions: vec![canvas_region(0, 20_000, vec![gene("c", 1000, 3000, "dA", '+')],
                    painted(20_000, 1000..3000, 10..10))],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
            TargetResult {
                regions: vec![canvas_region(0, 20_000, vec![gene("c", 6000, 8000, "rB", '-')],
                    vec![b'N'; 20_000])],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
        ];
        let sts = xspecies_backfill(&mut ts, &xsp_loci());
        assert_eq!(sts[1].filled_bp, 2000);
        let r = &ts[1].regions[0];
        for k in 0..2000u64 {
            let got = r.seq[7999 - k as usize]; // rB 5' 端 = end-1
            assert_eq!(got, b"ACGT"[(k % 4) as usize], "k={k}");
        }
    }

    /// receiver 已有直接证据的位置让位；dup_share_of / pan 总表语义一致。
    #[test]
    fn xspecies_backfill_respects_direct_evidence_and_manifest_semantics() {
        let mut ts = [
            TargetResult {
                regions: vec![canvas_region(0, 20_000, vec![gene("c", 1000, 3000, "dA", '+')],
                    painted(20_000, 1000..3000, 10..10))],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
            TargetResult {
                regions: vec![canvas_region(0, 20_000, vec![gene("c", 6000, 8000, "rB", '+')],
                    vec![b'N'; 20_000])],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
        ];
        ts[1].regions[0].seq[6000] = b'X'; // receiver 5' 第一位直接证据
        let sts = xspecies_backfill(&mut ts, &xsp_loci());
        assert_eq!(sts[1].filled_bp, 1999);
        assert_eq!(ts[1].regions[0].seq[6000], b'X');
        assert_eq!(dup_share_of(&ts[1], 0, "rB").0, "xspecies");
        assert_eq!(dup_share_of(&ts[1], 0, "rB").1, 2000, "1 直接 + 1999 借来");
        assert_eq!(dup_share_of(&ts[0], 0, "dA").0, "-", "donor 无成员注解：非 dup 世界");
        // 幂等：再跑一次不重复借（位已非 N）
        let again = xspecies_backfill(&mut ts, &xsp_loci());
        assert_eq!(again[1].filled_bp, 0);
    }

    /// xspecies 借来的碱基在未开 --fill-gaps / --local-assemble 时也同步进
    /// primary pseudo（只填 N、只限记录坐标）；第二套等位 pseudo 不混入。
    #[test]
    fn write_pseudo_carries_xspecies_fills_without_gap_fill() {
        let mut ts = [
            TargetResult {
                regions: vec![canvas_region(
                    0,
                    20_000,
                    vec![gene("c", 1000, 3000, "dA", '+')],
                    painted(20_000, 1000..3000, 1050..1060),
                )],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
            TargetResult {
                regions: vec![canvas_region(
                    500,
                    20_500,
                    vec![gene("c", 6000, 8000, "rB", '+')],
                    vec![b'N'; 20_000],
                )],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            },
        ];
        let sts = xspecies_backfill(&mut ts, &xsp_loci());
        assert_eq!(sts[1].filled_bp, 1990);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: rand_seq(30_000, 91),
        }];
        let dir = std::env::temp_dir().join(format!("reseq_xsp_pseudo_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("p.fa");
        let gff = dir.join("p.gff3");
        write_pseudo(&fa, &gff, &ts[1], &refs, &[], PseudoMode::Region, 50).unwrap();
        let text = std::fs::read_to_string(&fa).unwrap();
        let seq: Vec<u8> = text
            .lines()
            .skip(1)
            .flat_map(|l| l.trim().bytes())
            .collect();
        assert_eq!(seq.len(), 20_000 + 100);
        // rB 在 region 内相对坐标 6000-500=5500；pseudo 内 pad+5500
        for k in 0..2000u64 {
            let got = seq[50 + 5500 + k as usize];
            if (50..60).contains(&k) {
                assert_eq!(got, b'N', "donor 的洞不传染 k={k}");
            } else {
                assert_eq!(got, b"ACGT"[(k % 4) as usize], "k={k}");
            }
        }
        // 只同步 xspecies 记录的位置：region 其余位置仍为 N
        assert!(seq[50..50 + 5500].iter().all(|&b| b == b'N'));
        assert!(seq[50 + 7500..50 + 20_000].iter().all(|&b| b == b'N'));
        let g = std::fs::read_to_string(&gff).unwrap();
        assert!(g.contains("status=full"), "{g}");
        assert!(g.contains("xspecies_bp=1990"), "{g}");
        // 第二套等位 pseudo 不混入 xspecies 填充
        let fa_alt = dir.join("alt.fa");
        let gff_alt = dir.join("alt.gff3");
        write_pseudo_alt(
            &fa_alt,
            &gff_alt,
            &ts[1],
            &refs,
            &[],
            PseudoMode::Region,
            50,
        )
        .unwrap();
        let ta = std::fs::read_to_string(&fa_alt).unwrap();
        let sa: Vec<u8> = ta.lines().skip(1).flat_map(|l| l.trim().bytes()).collect();
        assert!(
            sa.iter().all(|&b| b == b'N'),
            "alt pseudo 不应混入 xspecies 借来碱基"
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn parse_gene_parts_picks_longest_transcript() {
        let p = std::env::temp_dir().join(format!("reseq_parts_{}.gff", std::process::id()));
        std::fs::write(
            &p,
            "##gff-version 3\n\
chr1\tx\tgene\t101\t500\t.\t+\t.\tID=g1\n\
chr1\tx\tmRNA\t101\t500\t.\t+\t.\tID=g1.t1;Parent=g1\n\
chr1\tx\texon\t101\t200\t.\t+\t.\tParent=g1.t1\n\
chr1\tx\texon\t301\t500\t.\t+\t.\tParent=g1.t1\n\
chr1\tx\tCDS\t101\t200\t.\t+\t0\tParent=g1.t1\n\
chr1\tx\tCDS\t301\t450\t.\t+\t0\tParent=g1.t1\n\
chr1\tx\tmRNA\t101\t300\t.\t+\t.\tID=g1.t2;Parent=g1\n\
chr1\tx\texon\t101\t200\t.\t+\t.\tParent=g1.t2\n",
        )
        .unwrap();
        let parts = parse_gene_parts(&p).unwrap();
        std::fs::remove_file(&p).ok();
        let gp = parts.get("g1").expect("g1");
        assert_eq!(gp.exons, vec![(100, 200), (300, 500)]);
        assert_eq!(gp.cds, vec![(100, 200), (300, 450)]);
    }

    /// 逐外显子投影：两注释内含子长度不同（300 vs 200）时，第二外显子仍
    /// 对齐到受体自身外显子 5' 端（旧线性平移会整体错位 100 bp）。
    #[test]
    fn xspecies_exon_aware_resets_per_block() {
        let mut dseq = vec![b'N'; 10_000];
        for b in &mut dseq[100..300] {
            *b = b'A';
        }
        for b in &mut dseq[600..800] {
            *b = b'C';
        }
        dseq[300] = b'G'; // donor intron 5' 边界（300..600）
        dseq[599] = b'A'; // donor intron 3' 边界
        let mk = |reg: TargetRegion| TargetResult {
            regions: vec![reg],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let mut ts = [
            mk(canvas_region(
                0,
                10_000,
                vec![gene("c", 100, 800, "dA", '+')],
                dseq,
            )),
            mk(canvas_region(
                0,
                10_000,
                vec![gene("c", 1000, 1600, "rB", '+')],
                vec![b'N'; 10_000],
            )),
        ];
        let mut pd = HashMap::new();
        pd.insert(
            "dA".to_string(),
            GeneParts {
                exons: vec![(100, 300), (600, 800)],
                cds: vec![],
            },
        );
        let mut pr = HashMap::new();
        pr.insert(
            "rB".to_string(),
            GeneParts {
                exons: vec![(1000, 1200), (1400, 1600)],
                cds: vec![],
            },
        );
        let parts = vec![pd, pr];
        let loci = vec![(
            "L1".to_string(),
            vec![(0, "dA".to_string()), (1, "rB".to_string())],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        assert_eq!(sts[1].filled_bp, 402, "外显子 400 + 内含子两端 2");
        let r = &ts[1].regions[0];
        for k in 0..200 {
            assert_eq!(r.seq[1000 + k], b'A', "exon1 k={k}");
            assert_eq!(r.seq[1400 + k], b'C', "exon2 k={k}");
        }
        // 内含子两端按各自边界锚定（长度 300 vs 200 仍对齐 GT/AG 位）
        assert_eq!(r.seq[1200], b'G');
        assert_eq!(r.seq[1399], b'A');
        assert!(r.seq[1201..1399].iter().all(|&b| b == b'N'));
        assert!(r.seq[1600..].iter().all(|&b| b == b'N'));
    }

    /// ORF 门把会新引入内部终止的 CDS 密码子掩掉（宁留 N），其余位点照常借入。
    #[test]
    fn xspecies_orf_gate_masks_new_stop_codons_only() {
        let mut dseq = vec![b'A'; 1000];
        for b in dseq[150..300].iter_mut() {
            *b = b'C';
        }
        let make = |gname: &str, seq: Vec<u8>| TargetResult {
            regions: vec![canvas_region(
                0,
                1000,
                vec![gene("c", 100, 500, gname, '+')],
                seq,
            )],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let mut ts = [make("rG", vec![b'N'; 1000]), make("dBad", dseq)];
        let parts_for = |name: &str| {
            let mut m = HashMap::new();
            m.insert(
                name.to_string(),
                GeneParts {
                    exons: vec![(100, 500)],
                    cds: vec![(150, 300)],
                },
            );
            m
        };
        let parts = vec![parts_for("rG"), parts_for("dBad")];
        // 供体 CDS 段填 CCC（起始非 ATG、无终止 → NoStart 接纳）；改造成
        // 内部终止需要 ATG…TAA，因此这里直接把供体 CDS 设为带内部终止序列：
        let mut badseq = ts[1].regions[0].seq.clone();
        let cds = b"ATGAAATAAAAATAA"; // 15 bp 含 2 个内部 TAA
        for (i, b) in cds.iter().enumerate() {
            badseq[150 + i] = *b;
        }
        for b in badseq[165..300].iter_mut() {
            *b = b'G';
        }
        ts[1].regions[0].seq = badseq;
        let loci = vec![(
            "L1".to_string(),
            vec![(0, "rG".to_string()), (1, "dBad".to_string())],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        // 400 bp 映射位点中，两个新内部终止密码子（6 bp）被掩掉，其余全部借入
        assert_eq!(sts[0].filled_bp, 394);
        let r = &ts[0].regions[0];
        assert!(r.seq[156..159].iter().all(|&b| b == b'N'), "新终止密码子保持 N");
        assert!(r.seq[162..165].iter().all(|&b| b == b'N'), "新终止密码子保持 N");
        assert_eq!(r.seq[150], b'A');
        assert!(r.seq[100..150].iter().all(|&b| b == b'A'));
        assert!(r.seq[165..300].iter().all(|&b| b == b'G'));
        assert!(r.seq[300..500].iter().all(|&b| b == b'A'));
    }

    /// 供体 ORF 门：坏供体引入的内部终止密码子被掩掉；有 intact 供体时选它，
    /// 而不按覆盖/成员顺序选坏供体。
    #[test]
    fn xspecies_orf_gate_prefers_intact_and_masks_stop_in_bad_donor() {
        let mut good = Vec::with_capacity(300);
        good.extend_from_slice(b"ATG");
        for _ in 0..98 {
            good.extend_from_slice(b"AAA");
        }
        good.extend_from_slice(b"TAA");
        assert_eq!(good.len(), 300);
        let mut bad = good.clone();
        bad[15..18].copy_from_slice(b"TAA");
        let mk_donor = |name: &str, seq: &[u8]| {
            let mut d = vec![b'N'; 1000];
            d[100..400].copy_from_slice(seq);
            TargetResult {
                regions: vec![canvas_region(
                    0,
                    1000,
                    vec![gene("c", 100, 400, name, '+')],
                    d,
                )],
                stats: TargetStats::default(),
                timings: Default::default(),
                purge: Default::default(),
                novel: Vec::new(),
                novel_alt: Vec::new(),
                novel_groups: Vec::new(),
                dup: None,
                pruned_genes: Vec::new(),
            }
        };
        let mk_recv = || TargetResult {
            regions: vec![canvas_region(
                0,
                1000,
                vec![gene("c", 100, 400, "rG", '+')],
                vec![b'N'; 1000],
            )],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let parts_for = |names: &[&str]| {
            let mut m = HashMap::new();
            for n in names {
                m.insert(
                    (*n).to_string(),
                    GeneParts {
                        exons: vec![(100, 400)],
                        cds: vec![(100, 400)],
                    },
                );
            }
            m
        };
        // 只有坏供体 → 拒绝
        let mut ts = [mk_recv(), mk_donor("dBad", &bad)];
        let parts = vec![parts_for(&["rG"]), parts_for(&["dBad"])];
        let loci = vec![(
            "L1".to_string(),
            vec![(0, "rG".to_string()), (1, "dBad".to_string())],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        assert_eq!(sts[0].filled_bp, 297, "仅坏供体：掩掉 3 bp 新终止外全部借入");
        assert!(ts[0].regions[0].seq[115..118].iter().all(|&b| b == b'N'));
        assert_eq!(&ts[0].regions[0].seq[100..115], &good[..15]);
        assert_eq!(&ts[0].regions[0].seq[118..400], &good[18..300]);
        // 坏 + 好供体（坏在前）→ 选 intact 好供体
        let mut ts = [mk_recv(), mk_donor("dBad", &bad), mk_donor("dGood", &good)];
        let parts = vec![
            parts_for(&["rG"]),
            parts_for(&["dBad"]),
            parts_for(&["dGood"]),
        ];
        let loci = vec![(
            "L1".to_string(),
            vec![
                (0, "rG".to_string()),
                (1, "dBad".to_string()),
                (2, "dGood".to_string()),
            ],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        assert_eq!(sts[0].filled_bp, 300);
        assert_eq!(&ts[0].regions[0].seq[100..400], &good[..]);
    }

    /// 高覆盖受体（基因体覆盖 > 一半）的 CDS 仍含 N 时也触发 xspecies 借碱基；
    /// 只填 N、不改已有直接证据，并标记 manifest 的 xspecies 来源。
    #[test]
    fn xspecies_relaxed_trigger_fills_cds_n_in_covered_receiver() {
        let mut donor = vec![b'N'; 4000];
        // 999 bp intact CDS: ATG + 331×AAA + TAA；基因体 1000..2000 全覆盖
        for b in &mut donor[1000..2000] {
            *b = b'A';
        }
        donor[1000..1003].copy_from_slice(b"ATG");
        donor[1996..1999].copy_from_slice(b"TAA");
        // receiver 与 donor 同序列，但 CDS 中间 3 bp 为 N，且基因体覆盖 997/1000
        let mut recv = donor.clone();
        recv[1500..1503].copy_from_slice(b"NNN");
        let mk = |seq: Vec<u8>, name: &str| TargetResult {
            regions: vec![canvas_region(
                0,
                4000,
                vec![gene("c", 1000, 2000, name, '+')],
                seq,
            )],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let mut ts = [mk(donor, "dG"), mk(recv, "rG")];
        let parts_for = |name: &str| {
            let mut m = HashMap::new();
            m.insert(
                name.to_string(),
                GeneParts {
                    exons: vec![(1000, 1999)],
                    cds: vec![(1000, 1999)],
                },
            );
            m
        };
        let parts = vec![parts_for("dG"), parts_for("rG")];
        let loci = vec![(
            "L1".to_string(),
            vec![(0, "dG".to_string()), (1, "rG".to_string())],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        assert_eq!(sts[1].genes_filled, 1);
        assert_eq!(sts[1].filled_bp, 3, "仅借 CDS 中 3 个 N 位点");
        assert_eq!(&ts[1].regions[0].seq[1500..1503], b"AAA");
        // receiver 其余直接证据保持不动
        assert_eq!(ts[1].regions[0].seq[1000], b'A'); // 原本 ATG 的 A 保留
        assert_eq!(ts[1].regions[0].seq[1001], b'T');
        assert_eq!(dup_share_of(&ts[1], 0, "rG").0, "xspecies");
    }

    /// ORF 门：供体只填一部分 CDS（结果仍含 N）时，也掩掉新引入的内部终止
    /// 密码子而保留其余填充。
    #[test]
    fn xspecies_orf_gate_masks_new_stop_with_residual_n() {
        let mut dseq = vec![b'N'; 1000];
        // donor 覆盖充分（基因体 100..500 均非 N），内部包含 TAA
        dseq[100..500].fill(b'A');
        dseq[150..153].copy_from_slice(b"ATG");
        dseq[180..183].copy_from_slice(b"TAA");
        dseq[297..300].copy_from_slice(b"TAA");
        let make = |name: &str, seq: Vec<u8>| TargetResult {
            regions: vec![canvas_region(
                0,
                1000,
                vec![gene("c", 100, 500, name, '+')],
                seq,
            )],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let mut rseq = vec![b'N'; 1000];
        rseq[100..150].fill(b'A');
        rseq[250] = b'N'; // 残余 N：填完后 orf_class 仍是 HasN
        rseq[300..500].fill(b'A');
        let mut ts = [make("rG", rseq), make("dBad", dseq)];
        let parts_for = |name: &str| {
            let mut m = HashMap::new();
            m.insert(
                name.to_string(),
                GeneParts {
                    exons: vec![(150, 300)],
                    cds: vec![(150, 300)],
                },
            );
            m
        };
        let parts = vec![parts_for("rG"), parts_for("dBad")];
        let loci = vec![(
            "L1".to_string(),
            vec![(0, "rG".to_string()), (1, "dBad".to_string())],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        // 供体 CDS 150..300 共 150 个非 N：仅内部终止密码子 180..183? 被掩掉
        // （150..153 为起始 ATG，180..183 为内部 TAA；末 3 bp 是终止密码子不算内部）
        assert_eq!(sts[0].filled_bp, 147);
        assert!(ts[0].regions[0].seq[180..183].iter().all(|&b| b == b'N'));
        assert_eq!(&ts[0].regions[0].seq[150..153], b"ATG");
        assert!(ts[0].regions[0].seq[153..180].iter().all(|&b| b == b'A'));
        assert_eq!(&ts[0].regions[0].seq[297..300], b"TAA");
    }

    /// CdsN 触发：高覆盖受体的 CDS 已完整、仅 UTR/内含子含 N 时不借，
    /// 避免无谓增加 xspecies 标注。
    #[test]
    fn xspecies_cds_trigger_skips_body_only_n_in_covered_gene() {
        let mut donor = vec![b'N'; 4000];
        for b in &mut donor[1000..2000] {
            *b = b'A';
        }
        donor[1000..1003].copy_from_slice(b"ATG");
        donor[1495..1498].copy_from_slice(b"TAA");
        let mut recv = donor.clone();
        recv[1800] = b'N'; // CDS (1000..1498) 完整，仅 UTR/内含子缺 1 bp
        let mk = |seq: Vec<u8>, name: &str| TargetResult {
            regions: vec![canvas_region(
                0,
                4000,
                vec![gene("c", 1000, 2000, name, '+')],
                seq,
            )],
            stats: TargetStats::default(),
            timings: Default::default(),
            purge: Default::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        let mut ts = [mk(donor, "dG"), mk(recv, "rG")];
        let parts_for = |name: &str| {
            let mut m = HashMap::new();
            m.insert(
                name.to_string(),
                GeneParts {
                    exons: vec![(1000, 2000)],
                    cds: vec![(1000, 1498)],
                },
            );
            m
        };
        let parts = vec![parts_for("dG"), parts_for("rG")];
        let loci = vec![(
            "L1".to_string(),
            vec![(0, "dG".to_string()), (1, "rG".to_string())],
        )];
        let sts = xspecies_backfill_with_parts(&mut ts, &loci, &parts);
        assert_eq!(sts[1].genes_filled, 0);
        assert_eq!(sts[1].filled_bp, 0);
    }

    /// manifest：dup=None 与默认列完全一致；dup=Some 时追加两列。
    #[test]
    fn manifest_dup_columns_opt_in() {
        let mut res_plain = painted_gang_res('+');
        res_plain.dup = None; // 默认路径：无 dup 列
        let mut res_dup = painted_gang_res('+');
        let refs = vec![RefRecord {
            accession: "c".into(),
            seq: vec![b'A'; 20_000],
        }];
        let p = std::env::temp_dir().join(format!("mani_{}.tsv", std::process::id()));
        write_gene_manifest(&p, &res_plain, &refs).unwrap();
        let plain = std::fs::read_to_string(&p).unwrap();
        {
            let ann = res_dup.dup.as_mut().unwrap();
            ann.copied.insert((0, "gB".to_string()), 100);
            // 两条拷贝由同一条 primary contig 携带（塌缩）：hap 同号
            ann.hap.insert((0, "gA".to_string()), 7);
            ann.hap.insert((0, "gB".to_string()), 7);
            ann.dosage.insert((0, "gA".to_string()), 2.0);
            ann.dosage.insert((0, "gB".to_string()), 2.0);
        }
        write_gene_manifest(&p, &res_dup, &refs).unwrap();
        let with = std::fs::read_to_string(&p).unwrap();
        let _ = std::fs::remove_file(&p);
        let ph: Vec<&str> = plain.lines().next().unwrap().split('\t').collect();
        let wh: Vec<&str> = with.lines().next().unwrap().split('\t').collect();
        assert_eq!(ph.len(), 15);
        assert_eq!(&wh[15..], &["dup_group", "dup_share", "dup_hap", "dup_dosage"]);
        let rows: Vec<&str> = with.lines().skip(1).collect();
        let (r0, r1) = (rows[0], rows[1]);
        assert!(r0.ends_with("\tg0\tdirect\tc7\t2.00"), "gA: {r0}");
        assert!(r1.ends_with("\tg0\tshared\tc7\t2.00"), "gB: {r1}");
        // 局外行四列全 `-`
        assert!(r0.matches('\t').count() >= 18);
    }

    /// 剂量 = Σ placement.cov_mean×体交叠 / 体长 / λ（双等位 7.4+0.2 形态）。
    #[test]
    fn dup_dosage_from_placement_cov_mean() {
        let mut res = painted_gang_res('+');
        {
            let ann = res.dup.as_mut().unwrap();
            ann.member_slices.insert((0, "gA".to_string()), (1000, 3000));
            ann.member_slices.insert((0, "gB".to_string()), (12_000, 14_000));
            ann.lambda = 15.0;
        }
        res.regions[0].placements = vec![
            TargetPlacement { qstart: 0,
                contig: 0,
                start: 1000,
                len: 2000,
                flip: false,
                anchors: 5,
                source: PlacementSource::Dna,
            },
            TargetPlacement { qstart: 0,
                contig: 1,
                start: 1050,
                len: 2000,
                flip: false,
                anchors: 5,
                source: PlacementSource::Dna,
            },
        ];
        let u = |cov: f64| Unitig {
            n_kmers: 1980,
            seq: vec![b'A'; 2000],
            cov_min: 5,
            cov_mean: cov,
            cov_max: 9,
            lonely_left: false,
            lonely_right: false,
            bucket: 0,
        };
        let contigs = vec![u(7.4), u(0.2)];
        dup_dosage(&mut res, &contigs);
        let ann = res.dup.as_ref().unwrap();
        let want = (7.4 * 2000.0 + 0.2 * 1950.0) / 2000.0 / 15.0;
        assert!(
            (ann.dosage[&(0, "gA".to_string())] - want).abs() < 1e-9,
            "{:?}",
            ann.dosage
        );
        assert_eq!(ann.dosage[&(0, "gB".to_string())], 0.0, "无摆放成员剂量 0");
    }

    /// 域内两拷贝各自由独立 contig 携带：hap 记录到各自的 primary，
    /// member_slices 就位，无跨成员对则豁免计数为 0。
    #[test]
    fn gang_extract_fills_hap_from_owning_placements() {
        let refs = vec![RefRecord {
            accession: "c".into(),
            seq: rand_seq(30_000, 51),
        }];
        let genes = vec![
            gene("c", 1000, 3000, "gA", '+'),
            gene("c", 6000, 7000, "gX", '+'),
            gene("c", 12000, 14000, "gB", '+'),
        ];
        let (regions, _) = build_regions(&genes, &refs, 1000);
        let (regs, mut ann) = merge_gang_regions(&regions, &[dgroup(0, "c", &["gA", "gB"])], &refs);
        assert_eq!(ann.member_slices.get(&(0, "gA".to_string())), Some(&(1000, 3000)));
        assert_eq!(
            ann.member_slices.get(&(0, "gB".to_string())),
            Some(&(12_000, 14_000))
        );
        let contigs = vec![
            mk(refs[0].seq[1000..3000].to_vec()),
            mk(refs[0].seq[12_000..14_000].to_vec()),
        ];
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        let res = extract_targets_with_links(&contigs, &refs, regs, &[], &[], &p, Some(&mut ann)).unwrap();
        assert_eq!(res.regions[0].placements.len(), 2, "两拷贝各自锚定");
        assert_eq!(ann.hap.get(&(0, "gA".to_string())), Some(&0));
        assert_eq!(ann.hap.get(&(0, "gB".to_string())), Some(&1));
        assert_eq!(ann.purge_exempt, 0, "摆放不重叠：不该有豁免发生");
    }

    /// 串联重复参考域（拷贝体 2kb、间距 500bp、B 在局部 100..200 密集分歧）：
    /// 带 flank 外溢的两条拷贝 contig 投影互有重叠。给 gang 注解 → 豁免双留；
    /// 不给注解（默认路径语义）→ 同一对数据会被当等位 purge 掉一条。
    /// 豁免的全部意义与"不得过头"在同一对数据上同时钉死。
    #[test]
    fn gang_extract_exempt_keeps_copies_but_purges_real_alleles() {
        let mut seq = rand_seq(10_000, 61);
        let body = rand_seq(2000, 63);
        seq[1000..3000].copy_from_slice(&body);
        let mut b2 = body.clone();
        for pos in (100..200).step_by(5) {
            b2[pos] = if b2[pos] == b'A' { b'C' } else { b'A' };
        }
        seq[3500..5500].copy_from_slice(&b2);
        let refs = vec![RefRecord {
            accession: "c".into(),
            seq,
        }];
        let genes = vec![
            gene("c", 1000, 3000, "gA", '+'),
            gene("c", 3500, 5500, "gB", '+'),
        ];
        // flank 1000：两区在 build_regions 就并入同一 region（夹具前提）
        let (regions, _) = build_regions(&genes, &refs, 1000);
        assert_eq!(regions.len(), 1, "夹具前提：两基因同域");
        let (regs, mut ann) = merge_gang_regions(&regions, &[dgroup(0, "c", &["gA", "gB"])], &refs);
        assert_eq!(regs.len(), 1);
        let mut p = TargetParams::defaults();
        p.seed_k = 15;
        p.allele_min_overlap = 0.2; // 让重叠对进入比较（gate 本身另有单测）
        let contigs = vec![
            mk(refs[0].seq[400..3400].to_vec()), // 拷贝 A + 两侧外溢
            mk(refs[0].seq[2700..5700].to_vec()), // 拷贝 B + 两侧外溢
        ];
        let res = extract_targets_with_links(
            &contigs,
            &refs,
            regs,
            &[],
            &[],
            &p,
            Some(&mut ann),
        ).unwrap();
        assert_eq!(res.regions[0].placements.len(), 2, "两条拷贝都该留住");
        assert_eq!(res.purge.purged.len(), 0, "近同拷贝对不得被当等位删");
        assert!(
            ann.purge_exempt >= 1,
            "建图阶段豁免必须记账，got {}",
            ann.purge_exempt
        );
        assert_eq!(ann.hap.get(&(0, "gA".to_string())), Some(&0));
        assert_eq!(ann.hap.get(&(0, "gB".to_string())), Some(&1));

        // 对照：同一数据、同一 region，不给 dup 注解 → 该对就是会被 purge。
        let res2 = extract_targets_with_links(&contigs, &refs, regions, &[], &[], &p, None).unwrap();
        assert_eq!(res2.regions[0].placements.len(), 1, "对照 purge 掉一条");
        assert_eq!(res2.purge.purged.len(), 1);
        assert_eq!(res2.purge.purged[0].class, allele::PurgeClass::Allelic);
    }

    #[test]
    fn filter_cds_keeps_only_in_region() {
        use crate::protein::Cds;
        let refs = vec![RefRecord { accession: "c1".into(), seq: vec![b'A'; 10_000] }];
        let regions = vec![RegionDef { seqid_idx: 0, start: 1000, end: 2000, genes: vec![] }];
        let mk = |start: i64, end: i64, seqid: &str| Cds {
            seqid: seqid.into(),
            start,
            end,
            minus: false,
            phase: 0,
            parent: "p".into(),
        };
        // 0=全内保留；跨界/窗外/seqid 无 ref → 弃
        let cds = vec![
            mk(1100, 1200, "c1"),
            mk(900, 1100, "c1"),
            mk(1900, 2100, "c1"),
            mk(1100, 1200, "zz"),
            mk(3000, 3100, "c1"),
        ];
        let keep = filter_cds_to_regions(&cds, &refs, &regions);
        assert_eq!(keep.len(), 1);
        assert_eq!(keep[0].start, 1100);
    }
    /// pan-graph-assist 执行层：问题位点锚定 + 只填 N 回写 + 非 full 基因改善
    /// 校验 + 统计同步（含"锚得上但不改善"的回滚路径）。
    #[test]
    fn panassist_merge_readmits_only_improving_hits() {
        let refseq = rand_seq(2000, 77);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let gene = Gene {
            seqid: "chr1".into(),
            start: 200,
            end: 900,
            name: "g0".into(),
            strand: '+',
        };
        let def = RegionDef {
            seqid_idx: 0,
            start: 0,
            end: 2000,
            genes: vec![gene],
        };
        // region 共识：基因体全 N（missing），两侧已有参考碱基
        let mut seq = refseq.clone();
        for b in &mut seq[200..900] {
            *b = b'N';
        }
        let mut res = TargetResult {
            regions: vec![TargetRegion {
                def,
                seq,
                depth_sum: 0,
                covered: 1300,
                placements: Vec::new(),
            }],
            stats: TargetStats {
                num_regions: 1,
                missing_regions: 1,
                ..TargetStats::default()
            },
            timings: TargetTimings::default(),
            purge: PurgeResult::default(),
            novel: Vec::new(),
            novel_alt: Vec::new(),
            novel_groups: Vec::new(),
            dup: None,
            pruned_genes: Vec::new(),
        };
        // contigs[0] 占位（原 contig 表）；contigs[1] = 基因体内段（能改善）；
        // contigs[2] = 基因体外段（锚得上但不改善 → 回滚）
        let contigs = vec![
            mk(b"ACGT".to_vec()),
            mk(refseq[300..800].to_vec()),
            mk(refseq[1000..1500].to_vec()),
        ];
        let p = TargetParams::defaults();
        let items = vec![
            RescueItem {
                ledger_idx: 0,
                contig: 2,
            },
            RescueItem {
                ledger_idx: 1,
                contig: 1,
            },
        ];
        let m = panassist_merge(&mut res, &refs, &[0], &items, &contigs, &p);
        assert_eq!(m.anchored, 2, "两段都能锚定到问题位点");
        assert_eq!(m.hits.len(), 1, "只有真正改善基因体的那条登记");
        let h = &m.hits[0];
        assert_eq!((h.ledger_idx, h.contig, h.region), (1, 1, 0));
        assert_eq!((h.start, h.flip), (300, false));
        assert!(h.anchors >= 100, "anchors={}", h.anchors);
        assert_eq!(h.painted_bp, 500);
        assert_eq!((h.gene.as_str(), h.status_before), ("g0", "missing"));
        assert_eq!(m.painted_bp, 500);
        let r = &res.regions[0];
        assert_eq!(r.placements.len(), 1);
        assert_eq!(r.placements[0].source, PlacementSource::PanRescue);
        assert_eq!(r.placements[0].start, 300);
        assert_eq!(r.covered, 1800);
        assert_eq!(r.seq[300..800], refseq[300..800]);
        assert_eq!(res.stats.placements, 1);
        assert_eq!(res.stats.covered_bp, 1800);
        assert_eq!(res.stats.regions_with_contigs, 1);
        assert_eq!(res.stats.missing_regions, 0);
        assert_eq!(res.stats.contigs_placed, 1);
        assert_eq!(res.stats.pan_rescue_placements, 1);
        assert_eq!(res.stats.pan_rescue_bp, 500);
        assert_eq!(res.stats.pan_rescue_regions, 1);
        // 空问题位点 / 空候选 → 不动作
        let m2 = panassist_merge(&mut res, &refs, &[], &items, &contigs, &p);
        assert_eq!(m2.hits.len(), 0);
        assert_eq!(res.regions[0].placements.len(), 1);
        // summary JSON 条件块：expect_copies Some 才出现 pan_* 键
        let mut tp = TargetParams::defaults();
        let js_off = summary_json(&res, &tp);
        assert!(!js_off.contains("pan_rescue_placements"));
        tp.expect_copies = Some(vec![1]);
        let js_on = summary_json(&res, &tp);
        assert!(js_on.contains("\"pan_rescue_placements\": 1"), "{js_on}");
        assert!(js_on.contains("\"pan_rescue_bp\": 500"));
        assert!(js_on.contains("\"pan_rescue_regions\": 1"));
        assert!(js_on.contains("\"pan_problem_regions\": 0"));
    }
    #[test]
    fn place_contig_pieces_splits_at_indel_and_matches_old_path_without_indel() {
        let refseq = rand_seq(400, 99);
        let refs = vec![RefRecord {
            accession: "chr1".into(),
            seq: refseq.clone(),
        }];
        let regions = vec![RegionDef {
            seqid_idx: 0,
            start: 0,
            end: 400,
            genes: Vec::new(),
        }];
        let idx = TargetIndex::build(&refs, &regions, 11);
        let mut p = TargetParams::defaults();
        p.min_anchors = 2;
        p.cluster_tol = 200;

        // 无 indel：旧路径与分段路径都应是单块、同起点。
        let contig0 = refseq[50..250].to_vec();
        let old = idx.place_contig(&contig0, &regions, &p).unwrap();
        let (rid, med, flip, anchors, pieces) =
            idx.place_contig_pieces(&contig0, &regions, &p).unwrap();
        assert_eq!((rid, med, flip, anchors), old);
        assert_eq!(pieces, vec![(med, 0, contig0.len())]);

        // 删除 ref[120] 的 1 bp：亲子 indel 两侧锚点 offset 差 1，应拆块并
        // 让每块碱基仍映射回正确的参考坐标（而不是尾部整体错位）。
        let mut contig = refseq[50..120].to_vec();
        contig.extend_from_slice(&refseq[121..250]);
        let (rid, _med, flip, _anchors, pieces) =
            idx.place_contig_pieces(&contig, &regions, &p).unwrap();
        assert_eq!(rid, 0);
        assert!(!flip);
        assert!(pieces.len() >= 2, "pieces={pieces:?}");
        let mut covered = 0usize;
        for &(start, qstart, plen) in &pieces {
            for j in 0..plen {
                let rp = start + j as i64;
                assert!(
                    rp >= 0 && rp < 400,
                    "out of range rp={rp} pieces={pieces:?}"
                );
                assert_eq!(
                    refseq[rp as usize],
                    contig[qstart + j],
                    "piece base mismatch at q={} pieces={pieces:?}",
                    qstart + j
                );
            }
            covered += plen;
        }
        assert_eq!(covered, contig.len());
    }
}

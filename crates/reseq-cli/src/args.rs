//! 命令行解析（零依赖手写）。

use std::path::PathBuf;

use reseq_graph::target::PseudoMode;
use reseq_kmer::SeqType;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CountBackend {
    Auto,
    Memory,
    Bucket,
    /// Bloom 门控单遍 solid-only（内存受限模式；见 reseq-kmer::bf 文档）
    Sketch,
}

/// `--read-cache`：计数阶段解码 reads 的复用形态。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CacheChoice {
    /// 当前 Auto==Ram；--max-mem 暂为 advisory，不自动切 disk
    Auto,
    /// 全部常驻内存（最快）
    Ram,
    /// 流式写盘到 --temp-dir，消费者按解析序回读（省 ~11 GB 峰值）
    Disk,
    /// 不缓存，各阶段各自重读 FASTQ
    None,
}

#[derive(Debug, Clone)]
pub struct Config {
    pub left: Vec<PathBuf>,
    pub right: Vec<PathBuf>,
    pub single: Vec<PathBuf>,
    pub seq_type: SeqType,
    pub k: usize,
    /// None = auto（直方图谷底）。
    pub min_cov: Option<u16>,
    pub cpu: usize,
    pub max_mem_bytes: Option<u64>,
    pub output: PathBuf,
    pub gfa: bool,
    pub cov_hist: bool,
    pub no_cleanup: bool,
    pub min_tip_len: Option<usize>,
    pub bubble_len: Option<usize>,
    pub bucket_bits: u32,
    pub count_backend: CountBackend,
    /// sketch 后端目标总假阳率（真 count=2 键误进 solid 表的概率）
    pub bf_fpr: f64,
    /// sketch Bloom 容量预算（distinct 键数）；None = 按输入体积粗估
    pub sketch_distinct: Option<usize>,
    pub no_scaffold: bool,
    /// 不缓存解码后的 PE reads：count/scaffold/补洞/局部组装各自流式重读，
    /// 峰值内存少 ~11 GB（实测数据），代价是多次解压。
    pub no_read_cache: bool,
    /// reads 缓存形态；`--no-read-cache` 等价 `--read-cache none`
    pub read_cache: CacheChoice,
    /// Disk 缓存文件目录（默认与产物同目录，用完自动删除）
    pub temp_dir: Option<PathBuf>,
    pub insert: Option<f64>,
    pub insert_sd: Option<f64>,
    pub scaffold_min_support: u32,
    pub scaffold_max_gap: Option<i64>,
    /// 跳过组装，直接从已有 contigs.fa 重跑下游（目标提取/伪染色体）。
    pub contigs: Option<PathBuf>,
    /// 重分析模式下可选：读取已有 scaffold_placements.tsv 恢复 PE 链接。
    pub links: Option<PathBuf>,
    // ---- 参考引导的基因区提取 ----
    pub reference: Option<PathBuf>,
    pub gff: Option<PathBuf>,
    pub flank: i64,
    pub target_seed_k: usize,
    pub target_min_anchors: usize,
    pub target_min_majority: f64,
    /// 按锚点 offset 分段投影 DNA placement（indel 处拆 colinear 块）。
    pub indel_aware_paint: bool,
    /// 用户是否显式指定过 --target-min-majority（--max-recall 不覆盖它）。
    pub min_majority_set: bool,
    /// recall-first：多数阈值降到 0.34，有覆盖就尽量输出碱基。
    pub max_recall: bool,
    /// 关闭候选补充通道（内部参数，不在公开帮助中展示）。
    pub no_novel: bool,
    pub novel_min_len: usize,
    pub novel_min_orf_aa: usize,
    /// 用 reads 共识填补 region 内的 N 缺口（需要 --left 输入）。
    pub fill_gaps: bool,
    /// 用户是否显式给过 --fill-gaps（pan 画布默认不自动开启补洞，显式给则开）。
    pub fill_gaps_explicit: bool,
    /// 补洞锚定 k-mer；0 = 使用 target_seed_k。
    pub fill_k: usize,
    /// 补洞最低深度与主碱基占比。
    pub fill_min_depth: u32,
    pub fill_min_frac: f64,
    /// 补洞锚定用 target 自身样本序列（自锚定），不用参考 k-mer / 参考平票。
    pub fill_self_anchor: bool,
    /// 自锚定无命中时回退参考 region 锚定（只定位 reads，不取参考碱基）。
    pub fill_ref_bait: bool,
    /// 区域局部组装（用招募 reads 建小图，填长缺口）。
    pub local_assemble: bool,
    /// 用户是否显式给过 --local-assemble（pan 画布默认不自动开局部组装）。
    pub local_assemble_explicit: bool,
    pub local_k: usize,
    pub local_min_cov: u16,
    pub local_min_reads: usize,
    pub local_min_contig: usize,
    pub local_max_branch: usize,
    /// Read-backed polishing（opt-in）：对 target_pseudo.fa 重新比对 reads，
    /// 用样本共识修正残留 SNP/小 indel，输出独立的 target_predict.fa。
    pub polish_reads: bool,
    /// polishing 短读比对器：minibwa（默认）或 minimap2。
    pub polish_aligner: String,
    /// minimap2 可执行文件名/路径。
    pub minimap2_bin: String,
    /// minibwa 可执行文件名/路径（含 index/map 子命令）。
    pub minibwa_bin: String,
    /// samtools 可执行文件名/路径（需含 consensus 子命令）。
    pub samtools_bin: String,
    pub polish_min_mq: u32,
    pub polish_min_depth: u32,
    pub polish_call_fract: f64,
    /// 0 = 跟随 --cpu。
    pub polish_threads: usize,
    pub protein_k: usize,
    pub pseudo_mode: PseudoMode,
    pub pseudo_pad: usize,
    /// 关闭等位识别/purge（默认开启）。
    pub no_purge_alleles: bool,
    pub allele_min_identity: f64,
    pub allele_min_overlap: f64,
    pub allele_min_bp: usize,
    pub allele_min_complexity: f64,
    pub allele_max_shift: i64,
    /// 样本 k-mer 覆盖峰 λ；None 时从 assembly_stats.json 自动读取。
    pub coverage_peak: Option<f64>,
    pub allele_max_cov_frac: f64,
    /// G6 purge 熔断：单 region 可扫描的等位 pair 预算（opt-in；**默认 0 =
    /// 不限/旧行为，产物逐字节**。守卫批实测合法串联段可触 1e7，故不做默认）。
    /// 超预算时放弃该段等位判定、摆放全保（宁留勿删）。
    pub allele_pair_budget: u64,
    /// 额外输出第二套等位伪染色体。
    pub alt_pseudo: bool,
    /// 显式串联/邻位重复分组契约（`reseq2gene dupscan` 产物）：给定则覆盖
    /// 默认自动分组；未给时按 [`Self::dup_backend`] 自动扫描后再做 gang 合并。
    pub dup_groups: Option<PathBuf>,
    /// 自动分组后端：`internal`（本仓 Rust 实现，默认）或 `jcvi`（外部环境）。
    pub dup_backend: String,
    /// jcvi 后端解释器；空 = 按 RESEQ2GENE_JCVI_PYTHON / RESEQ2GENE_PYTHON /
    /// python3 回退。
    pub dup_jcvi_python: String,
    /// `--no-dup-groups`：关闭默认自动分组，回到旧默认路径（逐字节等价）。
    /// 显式 `--dup-groups` 与它互斥。
    pub no_dup_groups: bool,
    /// pangenome 输入（assembly）：`--species NAME=GENOME:GFF` 可重复。
    /// 1 个 = `--ref/--gff` sugar（解析后归一化）；≥2 个 = 多参考模式，
    /// 种内 dup 分组默认与单参考同源（auto dupscan）；跨物种堆回、pan 总表
    /// 与辅助解图期望由 `--pan-loci`（panloci 产物）驱动。
    pub species: Vec<PanSpecies>,
    /// pan-loci 契约文件（`reseq2gene panloci` 产物，`#pan-loci v1`）。
    pub pan_loci: Option<PathBuf>,
    /// G4 画布裁剪（opt-in，仅多参考）：锚画布全量跑，其余画布只真跑差异
    /// 子集（私有 / 低 pident / 锚未摆上 / 含 dup 边）；保守且锚已摆的位点
    /// 在该画布记 `unevaluated`。需 `--pan-orth`；与 `--phase`/`--ploidy` 互斥
    /// （分类层吃每画布完整摆放证据，裁剪画布会造出假 0ofN / 假剂量）。
    pub pan_prune: bool,
    /// panorth 产物 `#pan-orth v1`（裁剪分箱的 pident 身份源，read_orth 消费）。
    pub pan_orth: Option<PathBuf>,
    /// 可裁所需直系同源对 pident 下限（含），范围 [0.5,1.0]。
    pub pan_prune_pident: f64,
    /// 锚画布物种名（默认 = 声明序第一个）。
    pub pan_anchor: Option<String>,
    /// 辅助解图·延迟裁决（opt-in，仅多参考）：cleanup 的 tip/bubble 败者不再
    /// 即删，而是带判因入坟场账本；Phase B 后按 `--pan-loci` 的期望存在性把
    /// 坟场 contig 锚回问题位点（manifest `sources` 增 `panrescue`，只填 N），
    /// 并把 loci.tsv 的期望拷贝数喂给等位 purge 的剂量门（paralog 宁留勿删）。
    /// 需 `--pan-loci`；首版与 `--pan-prune`/`--phase`/`--ploidy` 互斥。
    pub pan_graph_assist: bool,
    /// 坟场条目参与复活的最小长度（默认 60；低于此直接 REJECT_SHORT 不查画布）。
    pub pan_graph_assist_min_len: usize,
    /// F1 亚基因组分相（仅多参考 `--species`）：每条 contig 依跨画布摆放
    /// anchors 优势 margin 唯一归属（并列/不足 → ambig 不出序列），逐物种
    /// 用归属子集重走抽取，产纯净切片 `out.<sp>.phase.target_*`。
    pub phase: bool,
    /// 归属判定所需"头名 / 次高"最低倍数（[1,100]）。
    pub phase_margin: f64,
    /// 系谱标注（分相 QC 用）：`NAME=sp1,sp2` 可重复；F1 先验 = 每 locus
    /// 每系恰好命中 1 个单倍型。
    pub phase_lineages: Vec<(String, Vec<String>)>,
    /// 多倍体位点召回 `--ploidy P`（0 = 关；3–16）：按声明倍性召回等位拷贝，
    /// 不谎报四律见 reseq-graph::ploidy。与 --phase 互斥（机制正交）。
    pub ploidy: usize,
    /// 独立等位拷贝的最低剂量（默认 0.6，范围 [0.1,0.9]）。
    pub ploidy_min_dosage: f64,
    /// 多倍体全量等位序列（配 `--ploidy`，opt-in）：额外写
    /// `out.ploidy_alleles.fa`（所有 `recalled` 位点的全部等位拷贝）。默认只出
    /// 代表视图——`out.ploidy_top2.tsv` 与 `out.sub1.fa`（近参考侧）/
    /// `out.sub2.fa`（远侧）；sub1/sub2 是**按位点的局部标签、不是全基因组分相
    /// 的亚基因组**，准确归属请拿这两套序列去建多物种单基因树。
    pub ploidy_all: bool,
    /// 兼容保留：基因级判定已是 `--ploidy` 默认；写出为纯 no-op（旧脚本兼容）。
    pub ploidy_genes: bool,
    /// 旧区域级视图（opt-in，配 `--ploidy`）：按合并后的参考区域判定（相邻
    /// 基因共享一个 locus），outputs 的 region 列/记录名为 `locusN`、坐标=区域窗。
    pub ploidy_regions: bool,
    /// 兼容保留：参考同源池考据已是 `--ploidy` 默认；写出为纯 no-op（旧脚本兼容）。
    pub ploidy_ref_allele: bool,
    /// 关闭默认开启的参考同源池考据（opt-out，配 `--ploidy`）：回到只出旧四律
    /// 的 lowdepth 行为。
    pub no_ploidy_ref_allele: bool,
    /// read-backed 参考等位 fallback（opt-in，配 `--ploidy --fill-gaps`）：当同源
    /// contig 覆盖区分列不足时，用补洞阶段锚定 reads 的逐列碱基计数，按参考/非参考
    /// 共识 base 支持比估计参考等位剂量；仍仅接受升级 recalled 且过铁律 3/4。
    pub ploidy_read_ref: bool,
    /// read-backed 组件分相（opt-in，配 `--ploidy --local-assemble`，仅基因级）：
    /// 复用局部组装分箱 reads 的 placement 完整序列包含关系，作为 ploidy 分簇的
    /// 连锁边（冲突组件绝不合并），减少碎片链合并造成的嵌合共识。
    pub ploidy_read_phase: bool,
    /// pan 联合多倍体召回（opt-in，配 `--ploidy --species` 多画布）：按跨画布
    /// anchors 给 contig 定唯一 owner 画布，各画布只计 owner 证据，按 pan-locus
    /// 汇总统一剂量/四律并输出带画布/基因标签的等位簇。
    pub ploidy_pan: bool,
    /// 兼容保留：多倍体代表视图已默认开启；写出为纯 no-op（旧脚本兼容）。
    pub ploidy_top2: bool,
    /// 拼接受体蛋白招募通道——**默认开启**：零摆放 contig 交 miniprot 子进程
    /// 比对（属内批钉死 missing=100% 零摆放——本通道专治种子层全灭）。
    /// `--spliced` 为兼容 no-op 臂（G3 转默认前它是开关）；关通道用
    /// [`Self::no_spliced`]。
    pub spliced: bool,
    /// `--no-spliced`：关闭拼接收纳通道（产物逐字节等于 G3 前的默认路径）。
    pub no_spliced: bool,
    /// miniprot 可执行文件（裸名查 PATH；含目录按路径）。
    pub miniprot_bin: String,
    /// 喂 miniprot 的未摆放 contig 最短长度。
    pub spliced_min_contig: usize,
    /// cs 块最短 target 长度。
    pub spliced_min_block: usize,
    /// miniprot -G 最大内含子。
    pub spliced_max_intron: i64,
    pub verbose: bool,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            left: Vec::new(),
            right: Vec::new(),
            single: Vec::new(),
            seq_type: SeqType::Fq,
            k: 25,
            min_cov: None,
            cpu: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            max_mem_bytes: None,
            output: PathBuf::from("reseq_out"),
            gfa: false,
            cov_hist: false,
            no_cleanup: false,
            min_tip_len: None,
            bubble_len: None,
            bucket_bits: 8,
            count_backend: CountBackend::Auto,
            bf_fpr: 0.01,
            sketch_distinct: None,
            no_scaffold: false,
            no_read_cache: false,
            read_cache: CacheChoice::Auto,
            temp_dir: None,
            insert: None,
            insert_sd: None,
            scaffold_min_support: 3,
            scaffold_max_gap: None,
            contigs: None,
            links: None,
            reference: None,
            gff: None,
            flank: 5000,
            target_seed_k: 21,
            target_min_anchors: 2,
            target_min_majority: 0.6,
            indel_aware_paint: true,
            min_majority_set: false,
            max_recall: false,
            no_novel: false,
            novel_min_len: 200,
            novel_min_orf_aa: 90,
            fill_gaps: true,
            fill_gaps_explicit: false,
            fill_k: 0,
            fill_min_depth: 3,
            fill_min_frac: 0.5,
            fill_self_anchor: false,
            fill_ref_bait: false,
            local_assemble: true,
            local_assemble_explicit: false,
            local_k: 31,
            local_min_cov: 2,
            local_min_reads: 20,
            local_min_contig: 100,
            local_max_branch: 2,
            polish_reads: false,
            polish_aligner: "minibwa".into(),
            minimap2_bin: "minimap2".into(),
            minibwa_bin: "minibwa".into(),
            samtools_bin: "samtools".into(),
            polish_min_mq: 20,
            polish_min_depth: 1,
            polish_call_fract: 0.75,
            polish_threads: 0,
            protein_k: 5,
            pseudo_mode: PseudoMode::Chrom,
            pseudo_pad: 1000,
            no_purge_alleles: false,
            allele_min_identity: 0.90,
            allele_min_overlap: 0.80,
            allele_min_bp: 60,
            allele_min_complexity: 0.50,
            allele_max_shift: 10,
            coverage_peak: None,
            allele_max_cov_frac: 0.70,
            allele_pair_budget: 0,
            alt_pseudo: false,
            dup_groups: None,
            dup_backend: "internal".into(),
            dup_jcvi_python: String::new(),
            no_dup_groups: false,
            species: Vec::new(),
            pan_loci: None,
            pan_prune: false,
            pan_orth: None,
            pan_prune_pident: 0.95,
            pan_anchor: None,
            pan_graph_assist: false,
            pan_graph_assist_min_len: 60,
            phase: false,
            phase_margin: 2.0,
            phase_lineages: Vec::new(),
            ploidy: 0,
            ploidy_min_dosage: 0.6,
            ploidy_all: false,
            ploidy_genes: false,
            ploidy_regions: false,
            ploidy_ref_allele: false,
            no_ploidy_ref_allele: false,
            ploidy_read_ref: false,
            ploidy_read_phase: false,
            ploidy_pan: false,
            ploidy_top2: false,
            spliced: false,
            no_spliced: false,
            miniprot_bin: "miniprot".into(),
            spliced_min_contig: 300,
            spliced_min_block: 24,
            spliced_max_intron: 200_000,
            verbose: false,
        }
    }
}

/// 第二步 `predict` 的参数。真正的工作由内置的 `scripts/predict_genes.py` 完成，
/// 这里只做参数整理与输入路径解析。
#[derive(Debug, Clone)]
pub struct PredictConfig {
    /// assembly 步骤的 `-o` 前缀或输出目录。
    pub assembly: Option<PathBuf>,
    /// 显式覆盖伪基因组 / manifest。
    pub pseudo: Option<PathBuf>,
    pub manifest: Option<PathBuf>,
    pub ref_gff: Option<PathBuf>,
    pub outdir: Option<PathBuf>,
    pub species: String,
    pub threads: usize,
    pub max_genes: usize,
    pub min_covered: f64,
    pub min_identity: f64,
    pub min_gene_len: usize,
    pub min_placements: usize,
    pub allow_pe_only: bool,
    pub pad: usize,
    pub min_protein_aa: usize,
    pub no_orf_filter: bool,
    pub force: bool,
    pub skip_train: bool,
    pub skip_predict: bool,
    pub python: Option<PathBuf>,
}

impl Default for PredictConfig {
    fn default() -> Self {
        Self {
            assembly: None,
            pseudo: None,
            manifest: None,
            ref_gff: None,
            outdir: None,
            species: "reseq_predict".to_string(),
            threads: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            max_genes: 2000,
            min_covered: 0.95,
            min_identity: 0.97,
            min_gene_len: 300,
            min_placements: 2,
            allow_pe_only: false,
            pad: 1000,
            min_protein_aa: 50,
            no_orf_filter: false,
            force: false,
            skip_train: false,
            skip_predict: false,
            python: None,
        }
    }
}

/// `reseq2gene dupscan`：参考注释内的串联/邻位重复基因扫描（独立小步骤）。
#[derive(Debug, Clone)]
pub struct DupConfig {
    pub reference: PathBuf,
    pub gff: PathBuf,
    pub output: PathBuf,
    /// DNA canonical k-mer 长度
    pub k: usize,
    /// MinHash sketch 宽度
    pub sketch: usize,
    pub min_jaccard: f64,
    pub window_genes: usize,
    pub window_bp: i64,
    pub tandem_bp: i64,
    pub cpu: usize,
    pub verbose: bool,
    /// 分组后端："internal"（MinHash，默认）| "jcvi"（LAST + catalog tandem）
    pub backend: String,
    /// jcvi python 解释器（空 → $RESEQ2GENE_JCVI_PYTHON / $RESEQ2GENE_PYTHON / python3）
    pub jcvi_python: String,
    /// jcvi 工作目录（默认临时目录）
    pub jcvi_workdir: Option<PathBuf>,
    /// jcvi --tandem_Nmax：注释行序基因秩距离
    pub jcvi_nmax: usize,
    /// jcvi --percent_overlap（比对长度占较小体长的百分比）
    pub jcvi_percent_overlap: u32,
    /// 比对 evalue 上限（透传 catalog tandem）
    pub jcvi_evalue: String,
    /// 保留 jcvi 中间产物目录
    pub jcvi_keep_work: bool,
}

impl Default for DupConfig {
    fn default() -> Self {
        Self {
            reference: PathBuf::new(),
            gff: PathBuf::new(),
            output: PathBuf::from("reseq_dupgroups.tsv"),
            k: 17,
            sketch: 32,
            min_jaccard: 0.35,
            window_genes: 10,
            window_bp: 500_000,
            tandem_bp: 50_000,
            cpu: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            verbose: false,
            backend: "internal".into(),
            jcvi_python: String::new(),
            jcvi_workdir: None,
            jcvi_nmax: 10,
            jcvi_percent_overlap: 10,
            jcvi_evalue: "0.01".into(),
            jcvi_keep_work: false,
        }
    }
}

/// `reseq2gene panorth` 的一个物种输入：名字 + 基因组 + 注释。
#[derive(Debug, Clone)]
pub struct PanSpecies {
    pub name: String,
    pub genome: PathBuf,
    pub gff: PathBuf,
}

/// `reseq2gene panorth`：多基因组两两直系同源（LAST + RBH 自实现）。
#[derive(Debug, Clone)]
pub struct PanConfig {
    pub species: Vec<PanSpecies>,
    pub output: PathBuf,
    /// RBH 最低 identity（百分比）
    pub min_id: f64,
    /// lastal -e 与逐边 evalue 上限
    pub evalue: String,
    /// LAST 定位用 conda env python（空 → $RESEQ2GENE_JCVI_PYTHON / $RESEQ2GENE_PYTHON / python3）
    pub python: String,
    pub workdir: Option<PathBuf>,
    /// 并行物种对数（0 = 自动 min(4, 对数)）
    pub parallel_pairs: usize,
    pub keep_work: bool,
    pub cpu: usize,
    pub verbose: bool,
}

impl Default for PanConfig {
    fn default() -> Self {
        Self {
            species: Vec::new(),
            output: PathBuf::from("reseq_panorth.tsv"),
            min_id: 60.0,
            evalue: "0.01".into(),
            python: String::new(),
            workdir: None,
            parallel_pairs: 0,
            keep_work: false,
            cpu: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            verbose: false,
        }
    }
}

/// 解析 `--species NAME=GENOME:GFF` / `--species GENOME:GFF`（缺名按输入序
/// 编号 sp1/sp2/…）。路径本身不得含 `:`（Linux 惯例，违反时给明确报错）。
pub(crate) fn parse_species_token(tok: &str, idx: usize) -> Result<PanSpecies, ParseError> {
    let (name, paths) = match tok.split_once('=') {
        Some((n, p)) if !n.is_empty() && !p.is_empty() => (n.to_string(), p),
        _ if tok.contains('=') => {
            return Err(ParseError(format!(
                "--species 形如 NAME=GENOME:GFF 或 GENOME:GFF: {tok}"
            )))
        }
        _ => (String::new(), tok),
    };
    let mut segs = paths.split(':');
    let (g, a) = match (segs.next(), segs.next(), segs.next()) {
        (Some(g), Some(a), None) if !g.is_empty() && !a.is_empty() => (g, a),
        _ => {
            let why = if paths.matches(':').count() > 1 && name.is_empty() {
                "（路径含 : 时需 NAME= 前缀消歧）"
            } else {
                "（应为 GENOME:GFF 两段）"
            };
            return Err(ParseError(format!("--species 解析失败{why}: {tok}")));
        }
    };
    Ok(PanSpecies {
        name: if name.is_empty() {
            format!("sp{}", idx + 1)
        } else {
            name
        },
        genome: PathBuf::from(g),
        gff: PathBuf::from(a),
    })
}

/// `--phase-lineages NAME=sp1,sp2`：系名同物种名约束（无逗号/=、非前缀符），
/// 成员非空且组内不重复；成员是否对应已声明物种在 normalize_species 校验。
pub(crate) fn parse_phase_lineage(tok: &str) -> Result<(String, Vec<String>), ParseError> {
    let (name, members) = match tok.split_once('=') {
        Some((n, m)) if !n.is_empty() && !m.is_empty() => (n, m),
        _ => {
            return Err(ParseError(format!(
                "--phase-lineages 形如 NAME=sp1,sp2: {tok}"
            )))
        }
    };
    if name.contains(',') || name.starts_with('.') || name.starts_with('-') {
        return Err(ParseError(format!("--phase-lineages 系名非法: {name}")));
    }
    let mut sp: Vec<String> = Vec::new();
    for part in members.split(',') {
        if part.is_empty() || sp.iter().any(|s| s == part) {
            return Err(ParseError(format!("--phase-lineages 成员非法/重复: {tok}")));
        }
        sp.push(part.to_string());
    }
    Ok((name.to_string(), sp))
}

/// `reseq2gene panloci`：orth 边 ∪ 种内 dup gang → pan-locus 总表。
#[derive(Debug, Clone)]
pub struct PanlociConfig {
    pub species: Vec<PanSpecies>,
    /// `#pan-orth v1` 契约（panorth 产物）
    pub orth: PathBuf,
    pub output: PathBuf,
    /// gang 后端："internal" | "jcvi"（其余 dup/jcvi 参数与 dupscan 同义同默认）
    pub backend: String,
    pub k: usize,
    pub sketch: usize,
    pub min_jaccard: f64,
    pub window_genes: usize,
    pub window_bp: i64,
    pub tandem_bp: i64,
    pub jcvi_python: String,
    pub jcvi_workdir: Option<PathBuf>,
    pub jcvi_nmax: usize,
    pub jcvi_percent_overlap: u32,
    pub jcvi_evalue: String,
    pub jcvi_keep_work: bool,
    pub cpu: usize,
    pub verbose: bool,
}

impl Default for PanlociConfig {
    fn default() -> Self {
        let d = DupConfig::default();
        Self {
            species: Vec::new(),
            orth: PathBuf::new(),
            output: PathBuf::from("reseq_panloci.tsv"),
            backend: d.backend,
            k: d.k,
            sketch: d.sketch,
            min_jaccard: d.min_jaccard,
            window_genes: d.window_genes,
            window_bp: d.window_bp,
            tandem_bp: d.tandem_bp,
            jcvi_python: d.jcvi_python,
            jcvi_workdir: d.jcvi_workdir,
            jcvi_nmax: d.jcvi_nmax,
            jcvi_percent_overlap: d.jcvi_percent_overlap,
            jcvi_evalue: d.jcvi_evalue,
            jcvi_keep_work: d.jcvi_keep_work,
            cpu: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            verbose: false,
        }
    }
}

#[derive(Debug)]
pub enum Cli {
    Assembly(Box<Config>),
    Predict(Box<PredictConfig>),
    Dupscan(Box<DupConfig>),
    Panorth(Box<PanConfig>),
    Panloci(Box<PanlociConfig>),
}
pub const TOP_HELP: &str = "\
reseq2gene — 近缘种引导的编码区招募 + 基因预测

用法:
  reseq2gene assembly <reads_1.fq.gz> [reads_2.fq.gz] --ref REF.fa --gff REF.gff3 [选项] -o OUT
  reseq2gene assembly <reads> --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \
      --pan-loci loci.tsv [选项] -o OUT     # pangenome 多参考（跨物种共识堆回）
  reseq2gene predict  <assembly_out> --ref-gff REF.gff3 [选项]
  reseq2gene dupscan  --ref REF.fa --gff REF.gff3 -o groups.tsv
  reseq2gene panorth  --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 -o orth.tsv
  reseq2gene panloci  --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --orth orth.tsv -o loci.tsv

步骤:
  assembly   用 reads 构建 contig，并通过近缘种参考的唯一 k-mer / 蛋白锚点
             定位到参考基因区，输出样本编码区序列与伪染色体（target_pseudo.fa）
             ；--species 多参考时按 pan-locus 跨物种共识堆回（dup_share=xspecies），
             产物按物种切片 out.<sp>.target_* 并输出总表 out.pan_locus.tsv
  predict    用保守参考基因训练样本特异 Augustus 模型，再预测整条伪染色体，
             输出基因结构的 GFF3/GTF（可选；无 GPU 时的默认 CPU 流程）
  dupscan    扫描参考注释中的串联/邻位重复基因，输出分组契约 TSV，供
             assembly --dup-groups 做 gang 级共识（可选预处理）
  panorth    多基因组两两直系同源（LAST + RBH），输出 #pan-orth v1 契约，
             pangenome 流程第一步（panloci/assembly --species 消费）
  panloci    union-find(orth 边 ∪ 种内 dup gang 边) 合并全局泛基因座，
             输出 #pan-loci v1 主表 + PAV 统计表（pangenome 第二步）

输入约定:
  assembly 需要同时提供近缘种基因组（--ref）与注释（--gff）；
  位置参数为样本 reads：1 个 = 单端，2 个 = 双端 R1/R2。
  也兼容 --left/--right/--single 显式写法。

运行 `reseq2gene assembly --help` / `predict --help` / `dupscan --help` 查看详细选项。
";

pub const ASSEMBLY_HELP: &str = "\
reseq2gene assembly — 利用近缘种参考招募编码区并构建样本伪基因组

用法:
  reseq2gene assembly <reads_1.fq.gz> [reads_2.fq.gz] \
      --ref REF.fa --gff REF.gff3 [选项] -o OUT
  reseq2gene assembly --left R1.fq.gz[,R1b.fq.gz...] [--right R2.fq.gz...] \
      --ref REF.fa --gff REF.gff3 -o OUT
  reseq2gene assembly --single R.fq.gz --ref REF.fa --gff REF.gff3 -o OUT

输入:
  <reads>          1 个位置参数 = 单端；2 个 = 双端 R1 R2
  --ref FASTA      近缘种参考基因组（必需）
  --gff FILE       近缘种 GFF3/GTF 注释（必需）
  --left  LIST     PE 左端读段（逗号分隔多文件；.gz 自动解压）
  --right LIST     PE 右端读段
  --single LIST    单端读段
  --seq-type fq|fa 输入格式（默认 fq；fa 为 FASTA）
  --k INT          contig 构建 k-mer（1..=31，默认 25）

阈值/资源:
  --min-cov auto|INT solid k-mer 最低计数（默认 auto=直方图谷底）
  --cpu INT          线程数（默认全部可用核）
  --max-mem SIZE     内存护栏，如 24G / 8000M（默认不限制）
  --read-cache auto|ram|disk|none
                     解码 reads 复用方式（默认 ram 常驻）：disk=流式写盘按序
                     回读，省 ~11 GB 峰值（需临时空间 ≈reads 碱基总量，用完
                     自动删除）；none=各阶段各自重读 FASTQ（慢）。
                     --no-read-cache 等价 none
  --temp-dir DIR     disk 缓存目录（默认与产物同目录）
  --bucket-bits INT  minimizer 长度 ℓ（默认 8；桶数 ~4^ℓ）
  --count-backend auto|memory|bucket|sketch
                     auto: 内存表；bucket: 分桶路径（大规模数据）；
                     sketch: Bloom 门控 solid-only 单遍计数（大降低峰值内存，
                     solid 集合含 ≈fp 级假阳性、少数计数 +1；需 PE fastq 输入）
  --bf-fpr FLOAT     sketch 目标假阳率（默认 0.01）
  --sketch-distinct INT
                     sketch Bloom 预算键数（默认按输入体积 ×4 粗估）

清理/输出:
  --min-tip-len INT  tip 长度阈值（默认 max(2k+1,51)）
  --bubble-len INT   bubble 分支长度差阈值（默认 max(3k,100)）
  --no-cleanup       跳过 tip/bubble 清理
  --no-scaffold      跳过 PE scaffolding（默认有 PE 输入时启用）
  --insert FLOAT     指定 insert 均值（默认从同 contig pair 自动估计）
  --insert-sd FLOAT  指定 insert 标准差（默认自动）
  --scaffold-min-support INT  链接最少支持 pair 数（默认 3）
  --scaffold-max-gap INT      允许的最大正间隙（默认由 insert 分布推导）
  --gfa              额外输出 GFA1 图
  --cov-hist         输出 k-mer 计数直方图 TSV
  --contigs FASTA    跳过计数/组装，直接载入已有 contigs.fa 重跑下游
                     （用于快速调 --flank/--protein-k 或补出伪染色体；
                     配合 --fill-gaps/--local-assemble 时允许同时提供 reads）
  --links TSV        --contigs 模式下读取 scaffold_placements.tsv 恢复 PE 链接
  -o, --output PATH  输出前缀（默认 reseq_out）；产物 OUT.contigs.fa 等

编码区招募与投影:
  --ref FASTA        近缘种参考基因组（必需，与 --gff 同时提供）
  --gff FILE         GFF3/GTF 注释（必需；优先 gene，回退 mRNA/transcript/CDS）
  --flank INT        基因体两侧保留长度（默认 5000）
  --target-seed-k INT  锚定 k-mer（默认 21；近缘种分歧高可下调）
  --target-min-anchors INT  接受一个 contig 所需最少唯一锚点（默认 2）
  --target-min-majority F  投票多数阈值，低于该值填 N（默认 0.6）
  --max-recall       recall-first：多数阈值降到 0.34（未显式指定 majority 时），
                     有覆盖就尽量输出碱基
  --protein-k INT    蛋白招募的氨基酸 k-mer（默认 5；0 关闭蛋白锚定）
  --no-spliced       关闭拼接受体蛋白招募（该通道**默认开启**，需要 miniprot：
                     零摆放 contig 交其比对、cs 无缺口断块投影，专治属内高分歧
                     下的种子层全灭；关闭后全部产物逐字节等于 G3 前默认路径。
                     --spliced 保留为兼容 no-op）
  --miniprot-bin P   miniprot 可执行文件（默认查 PATH；含目录分隔按路径）
  --spliced-min-contig INT  喂 miniprot 的最短未摆放 contig（默认 300）
  --spliced-min-block INT   cs 无缺口块最短长度（默认 24）
  --spliced-max-intron INT  miniprot -G 最大内含子（默认 200000）
  --indel-aware-paint  DNA placement 按锚点 offset 分段投影（contig 内 indel
                     处拆成独立 colinear 块，避免尾部错位与拼接重复/缺失；
                     默认开启；--no-indel-aware-paint 回退旧投影路径）
  --fill-gaps       用 reads 共识填补 region 内的 N 缺口（只填 N、不覆盖已有
                     contig 碱基；单参考 assembly 默认开启，pan 画布须显式给
                     --fill-gaps 才开；--no-fill-gaps 关闭）
  --fill-k INT      补洞锚定 k-mer（默认 0 = 使用 --target-seed-k）
  --fill-min-depth INT  补洞最低深度（默认 3）
  --fill-min-frac F     补洞主碱基最低占比（默认 0.5；平票优先参考碱基）
  --fill-self-anchor 补洞锚定改用 target 自身已投影样本序列（只用样本
                     contig 的 k-mer；迭代把新填样本碱基当下一轮锚点，
                     不读参考 k-mer/参考碱基；远缘参考下更稳，须配
                     --fill-gaps；与 --phase 互斥）
  --fill-ref-bait   仅配 --fill-self-anchor：自锚定没命中的 read 再用参考
                     region k-mer 定位（只借参考坐标，不写参考碱基）
  --local-assemble  区域局部组装：把招募到每个 region 的 reads 做成小图，
                     unitig 链化后投影回 region，填补 P0 剩余长缺口（单参考
                     assembly 默认开启；pan 画布须显式给 --local-assemble；
                     --no-local-assemble 关闭）
  --local-k INT     局部组装 k（默认 31）
  --local-min-cov INT  建图最低 k-mer 覆盖（默认 2）
  --local-min-reads INT  一个 region 至少多少 reads 才组装（默认 20）
  --local-min-contig INT  输出 contig 最短长度（默认 100）
  --local-max-branch INT  链化最多允许分支数，超过即停止（默认 2）
  --polish-reads    备选后处理（opt-in，默认关闭；多数样本无需开启）：
                    用真实 reads 对 target_pseudo.fa 做参考-free polishing，
                    重新比对后经 samtools consensus 修正投影/补洞残留的
                    SNP 与小 indel，额外输出 out.target_predict.fa（与原
                    target_pseudo.fa/GFF 坐标契约分离；供 ANNEVO 等从头预测
                    器使用）。建议只在默认流程蛋白 BUSCO 仍偏低或组装高度
                    碎片化/高重复样本上尝试；需要外部可选依赖（默认
                    minibwa，可 --polish-aligner minimap2）与 samtools，
                    见 environment-polish.yml
  --polish-aligner S    polishing 比对器：minibwa（默认，全量大规模短读更快；
                    需先建 BWT 索引，峰值内存约 2×）或 minimap2（内存索引快、
                    蛋白 BUSCO 略高，无需预建索引）
  --minimap2-bin P  minimap2 可执行文件（默认查 PATH）
  --minibwa-bin P   minibwa 可执行文件（默认查 PATH）
  --samtools-bin P  samtools 可执行文件（默认查 PATH）
  --polish-min-mq INT    polishing 共识最低比对质量（默认 20）
  --polish-min-depth INT polishing 共识最低深度（默认 1）
  --polish-call-fract F  polishing 共识主碱基占比阈值（默认 0.75）
  --polish-threads INT   polishing 线程数（默认 0 = 跟随 --cpu）
  --pseudo-mode chrom|region  伪染色体组织方式（默认 chrom：每条参考序列一条，
                     坐标=参考坐标+pad；region：每个基因区一条）
  --pseudo-pad INT   伪染色体首尾 N 长度（默认 1000）
  --no-purge-alleles 关闭等位识别/清理（默认开启：每个 locus 保留一条 primary，
                     其余写入 target_purged.fa）
  --allele-min-identity F  判定等位的最低序列一致性（默认 0.90）
  --allele-min-overlap F   重叠至少占较短 contig 的比例（默认 0.80）
  --allele-min-bp INT      重叠绝对长度下限，默认 60
  --allele-min-complexity F  重叠区 8-mer 多样性下限，默认 0.50（过滤卫星重复）
  --allele-max-shift INT   一致性比较允许的坐标微调 bp（默认 10）
  --coverage-peak FLOAT    样本 k-mer 覆盖峰 λ；默认自动读取 assembly_stats.json
  --allele-max-cov-frac F  等位 contig 覆盖度上限占 λ 的比例（默认 0.70）
  --allele-pair-budget INT 单 region 等位 pair 扫描预算（opt-in）：超预算的串联阵列段
                     放弃等位判定、摆放全保（宁留勿删）。默认 0 = 不限（旧行为）；
                     百万级阵列段建议 10000000
  --alt-pseudo       额外输出第二套等位伪染色体（target_pseudo_alt.*）
  --dup-backend S   dup 分组后端（internal|jcvi，默认 internal）：jcvi 走
                     environment-jcvi.yml 的外部共线性后端
  --jcvi-python P   jcvi 后端解释器（空 = RESEQ2GENE_JCVI_PYTHON /
                     RESEQ2GENE_PYTHON / python3 回退）
  --no-dup-groups   关闭默认 dup 自动分组，回到旧默认路径（逐字节等价）
  --dup-groups TSV   显式覆盖默认自动分组（`reseq2gene dupscan` 产物）：同组
                     基因的 gene 区在参考坐标上合并为一个域做共识，再切片
                     堆回各成员；缓解拷贝间锚点证据相同造成的投票不一致与
                     误 purge
  产物: OUT.target_regions.fa / OUT.target_genes.fa /
        OUT.target_placements.tsv / OUT.target_summary.json /
        OUT.target_gene_manifest.tsv（每基因状态/覆盖/一致性）
        OUT.target_purged.fa / OUT.target_alleles.tsv / OUT.target_het.tsv
        OUT.target_pseudo.fa / OUT.target_pseudo.gff3 /
        OUT.target_novel.fa / OUT.target_novel.gff3 /
        OUT.target_novel_alt.fa / OUT.target_novel_alt.gff3 /
        OUT.target_novel_alleles.tsv / OUT.scaffold_placements.tsv /
        OUT.kmer_hist.tsv（--cov-hist）

其它:
  -h, --help         显示帮助
  --species NAME=FA:GFF  pangenome 多参考输入（可重复，顺序决定切片命名与
                     pan 表列序；NAME 省略时按 sp1/sp2… 编号）。1 个 =
                     --ref/--gff sugar；≥2 个 = 多参考模式：种内 dup 分组默认
                     auto dupscan（与单参考同源），pan-loci 驱动跨物种共识
                     堆回（manifest dup_share=xspecies），产物按物种切片 out.<sp>.target_*
                     + 总表 out.pan_locus.tsv。与 --ref/--gff/--dup-groups 互斥
  --pan-loci F       panloci 的 #pan-loci v1 产物（多参考 --species 必需）
  --pan-prune        画布裁剪（G4，opt-in）：锚画布全量跑，其余画布只真跑
                     差异子集（私有 / 低 pident / 锚未摆上 / 含 dup 边的位点），
                     被裁位点在该画布如实记 status=unevaluated（≠missing）；
                     需 --pan-orth；与 --phase/--ploidy 互斥（分类层要每画布
                     完整摆放证据）
  --pan-orth F       panorth 的 #pan-orth v1 产物（--pan-prune 分箱的 pident 源）
  --pan-prune-pident F  可裁所需直系同源对 pident 下限（默认 0.95，[0.5,1.0]）
  --pan-anchor S     锚画布物种名（默认 = --species 声明序第一个）
  --pan-graph-assist  辅助解图·延迟裁决（opt-in）：cleanup 败者入坟场账本，
                     Phase B 后按 pan-loci 期望存在性锚回问题位点（sources 记
                     panrescue、只填 N），purge 剂量门吃 loci.tsv 期望拷贝数；
                     out.pan_graveyard.tsv 全量可审计。需 --pan-loci；与
                     --pan-prune/--phase/--ploidy 互斥（首版）
  --pan-graph-assist-min-len INT  坟场条目参与复活的最短长度（默认 60）
  --phase            F1 亚基因组分相（≥2 且 ≤8 物种）：contig 按跨画布 anchors 优势
                     （≥ --phase-margin 倍）唯一归属，逐物种以归属子集重走抽取，
                     产纯净切片 out.<sp>.phase.target_*（禁用跨物种借用）+
                     out.phase.tsv / out.phase_locus.tsv
  --phase-margin F   归属所需头名/次高倍数（默认 2，范围 [1,100]）
  --phase-lineages NAME=sp1,sp2
                     系谱标注（可重复）：F1 QC 用，先验 = 每 locus 每系恰好
                     命中 1 个单倍型；判定写入 out.phase_locus.tsv lineage 列
  --ploidy P         多倍体位点召回（3–16，与 --phase 互斥）：按声明倍性给每个
                     位点召回等位拷贝并估剂量；不谎报四律——序列相同只出 1 条
                     +collapsed×m，证据不足宁缺毋滥；默认按**每个基因一个 locus**
                     （基因级，dup_hap 归属优先；--ploidy-regions 可回区域级）；
                     产 out.ploidy.tsv（#ploidy v1）+ 代表视图 out.ploidy_top2.tsv /
                     out.sub1.fa（近参考侧）/ out.sub2.fa（远侧）——每个 pair 一条
                     进 sub1、一条进 sub2；sub1/sub2 是按位点局部标签、非全基因组
                     分相亚基因组，准确归属请建多物种单基因树
  --ploidy-all      全量等位序列（配 --ploidy，opt-in）：额外写
                     out.ploidy_alleles.fa（所有 recalled 位点的全部等位拷贝）
  --ploidy-regions  旧区域级视图（opt-in）：按合并后的参考区域判定（相邻基因
                     共享一个 locus），输出 region 列/记录名为 locusN、坐标=区域窗
  --ploidy-genes    兼容保留：基因级判定（每个基因一个 locus，按基因体切证据、
                     dup_hap 归属优先）已默认开启，写出为纯 no-op
  --ploidy-ref-allele  兼容保留：参考同源池考据（lowdepth 位点上同源摆放覆盖区分列
                     并支持参考碱基时，把参考样共识作为独立等位入簇，仅在升级为
                     recalled 且通过四律时接受）已默认开启，写出为纯 no-op
  --no-ploidy-ref-allele
                     关闭默认开启的参考同源池考据（opt-out，配 --ploidy）：回到
                     只出旧四律的 lowdepth 行为
  --ploidy-read-ref read-backed 参考等位 fallback（opt-in，配 --ploidy --fill-gaps，
                     仅基因级）：lowdepth 候选在同源 contig 区分列覆盖不足时，用
                     锚定 reads 逐列参考/非参考共识碱基支持比估参考等位剂量；仍只
                     接受能升级 recalled 且通过铁律 3/4 的候选
  --ploidy-read-phase
                     read-backed 组件分相（opt-in，配 --ploidy --local-assemble，仅
                     基因级）：用局部组装分箱 reads 中完整包含 placement 序列的共现
                     连锁桥接碎片组件；合并前按冲突图拦截，绝不合并冲突等位
  --ploidy-pan       pan 跨画布联合多倍体召回（opt-in，配 --ploidy 与多画布
                     --species/--pan-loci，仅基因级）：按跨画布 anchors 给 contig
                     定唯一 owner 画布去重，各画布只计 owner 证据，按 pan-locus
                     汇总统一剂量/四律并标注等位所属画布/基因；输出
                     out.pan_ploidy.tsv + out.pan_ploidy_alleles.fa
  --ploidy-min-dosage F
                     独立拷贝最低剂量（默认 0.6，范围 [0.1,0.9]）
  --ploidy-top2    兼容保留：代表视图已默认开启，写出为纯 no-op（旧脚本兼容）
  --version          显示版本
  -v, --verbose      详细日志
";

pub const PREDICT_HELP: &str = "\
reseq2gene predict — 训练样本特异 Augustus 模型并预测伪基因组（可选，CPU 流程）

用法:
  reseq2gene predict <assembly_out> --ref-gff FILE [选项]

  第二步不是必须的：target_pseudo.fa 可直接交给 ANNEVO / Tiberius / Helixer /
  miniprot。本流程面向无 GPU、需要较高基因结构准确度的场景。

  <assembly_out> 为 assembly 步骤的 -o 前缀或输出目录（含 reseq.* 文件）。
  需要先在含 augustus、gffread 的 conda 环境里运行：
    conda activate reseq2gene

输入/输出:
  <assembly_out>            读取 <prefix>.target_pseudo.fa 与
                            <prefix>.target_gene_manifest.tsv
  --pseudo FILE             显式指定伪基因组 FASTA（覆盖 <assembly_out>）
  --manifest FILE           显式指定 target_gene_manifest.tsv
  --ref-gff FILE            近缘种参考 GFF3/GTF（必填）
  --outdir DIR              预测工作目录（默认 <prefix>_predict）
  --species NAME            Augustus species 名（默认 reseq_predict）

训练集:
  --max-genes INT           最多使用的保守训练基因数（默认 2000；0=全部）
  --min-covered F           基因区最低覆盖比例（默认 0.95）
  --min-identity F          与参考的最高一致性下限（默认 0.97）
  --min-gene-len INT        训练基因最短长度（默认 300）
  --min-placements INT      最少独立放置数（默认 2）
  --allow-pe-only           允许仅 PE 招募的基因进入训练集
  --min-protein-aa INT      训练蛋白最短长度（默认 50）
  --no-orf-filter           关闭训练 CDS 的蛋白完整性过滤
  --pad INT                 伪基因组 pad（header 缺失时，默认 1000）

运行:
  --threads INT             并行 augustus 进程数（默认可用核数）
  --skip-train              复用已有 species 模型，只预测
  --skip-predict            只准备训练集并训练，不预测
  --force                   覆盖已有模型与工作目录
  --python PATH             指定 Python 解释器（默认 $RESEQ2GENE_PYTHON 或 python3）

产物（--outdir 下）:
  training.gff / training_genes.tsv / training_proteins.fa
  augustus_config/species/<species>/
  predictions.gff3 / predictions.gtf / predict_summary.json
  parts/（按 pseudo record 切分）与 predictions_parts/（单条预测）
";

pub const DUPSCAN_HELP: &str = "\
reseq2gene dupscan — 扫描参考注释中的串联/邻位重复基因（可选预处理）

用法:
  reseq2gene dupscan --ref REF.fa --gff REF.gff3 -o groups.tsv [选项]

动机:
  串联/邻位拷贝的基因彼此近同：招募阶段两者的锚点证据几乎相同，逐位点各自
  画布投票会制造同位两版碱基的不一致（投影 N / 假杂合爆炸），且等位清理会
  把真实旁系当冗余错杀。dupscan 把它们归并成 gang，assembly --dup-groups 用
  gang 级共识招募，再按参考坐标堆回各成员。

算法（无外部依赖，确定性）:
  GFF CDS 按 parent 聚合成基因 → 每条基因取 canonical DNA k-mer 的
  bottom-k MinHash 签名 → 只在'同染色体 + 邻近窗口'内两两比较 Jaccard →
  连通分量 ≥2 成组；成员间隙 ≤ tandem_bp 记 tandem，否则 proximal。
  （全基因组远端共线性由可选 jcvi 后端负责，见 docs/references.md）

选项:
  --ref FASTA        参考基因组（必需）
  --gff FILE         GFF3/GTF 注释（必需）
  -o, --output PATH  输出分组 TSV（默认 reseq_dupgroups.tsv）
  --dup-k INT        DNA k-mer 长度（默认 17；分歧大可下调）
  --dup-sketch INT   MinHash 宽度（默认 32）
  --dup-min-jaccard F  建组最小相似度（默认 0.35）
  --dup-window-genes INT  向后看的基因数（默认 10）
  --dup-window-bp INT   窗口坐标上限（默认 500000）
  --dup-tandem-bp INT   tandem 分类间隙上限（默认 50000）
  --cpu INT          线程数（默认全部可用核）
  -v, --verbose      详细日志

jcvi 后端（--backend jcvi，需 conda 环境：jcvi + last）:
  比对用 LAST（CDS all-vs-all，jcvi ortholog 同款参数但不做 P98 anchor
  过滤——串联拷贝间常低于 98%，该过滤会清零），分组用 jcvi 'catalog tandem'
  （MCScan 式：秩窗口 + hitlen/evalue 门），tandem/proximal 分类与 min_sim
  由本项目按坐标与内部签名补全；产物 TSV 与 internal 后端完全同契约。
  --jcvi-python PATH  python 解释器（默认 $RESEQ2GENE_JCVI_PYTHON 或
                      $RESEQ2GENE_PYTHON 或 python3；其同级 bin 需有 lastdb/lastal）
  --jcvi-workdir DIR  中间文件目录（默认临时目录，跑完即删）
  --jcvi-nmax INT     catalog tandem --tandem_Nmax（默认 10，单位=注释行序基因秩）
  --jcvi-percent-overlap INT  比对长度 ≥ min(体长)×P%（默认 10）
  --jcvi-evalue STR   连边 evalue 上限（默认 0.01）
  --jcvi-keep-work    保留中间产物（调试）

产物（TSV 契约 '#dup-groups v1'）:
  group_id  seqid  lo  hi  class(tandem|proximal)  min_sim  members(comma)
  members 已沿 GFF 层级（CDS→mRNA→gene）解析为 gene 名并去重，与 assembly
  的基因命名一致；扁平注释保留原名。
";

pub const PANORTH_HELP: &str = "\
reseq2gene panorth — 多基因组两两直系同源（LAST + RBH，pangenome 第一步）

用法:
  reseq2gene panorth --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \\
      [更多 --species ...] -o orth.tsv [选项]

动机:
  pangenome 式招募需要跨参考的同源图：哪些基因是'同一个基因座'在不同基因组
  里的成员。jcvi 'catalog ortholog' 的锚点阶段硬编码 identity≥98% 过滤，
  近缘种/等倍型间 3-10% 分歧会被清零（实测 0 anchors 中止），故本项目自实现
  RBH：LAST 蛋白比对给出两向最优，互为 best hit 且过 identity 阈值才算边。
  串联旁系会互抢 best hit（RBH 天生一对一），跨物种多拷贝合并由
  panloci（union-find：orth 边 ∪ dupscan gang 边）完成。

选项:
  --species SPEC       物种输入，可重复（顺序决定编号与契约方向）。
                       形如 NAME=GENOME.fa:ANNO.gff3 或 GENOME.fa:ANNO.gff3
                       （缺名按输入序编 sp1/sp2/…；路径本身不得含 ':'）
  -o, --output PATH    输出 TSV（默认 reseq_panorth.tsv）
  --rbh-min-id F       RBH 最低比对 identity 百分比（默认 60）
  --pan-evalue STR     lastal -e 与逐边 evalue 上限（默认 0.01）
  --pan-python PATH    定位 LAST 的 conda env python（默认 $RESEQ2GENE_JCVI_PYTHON
                       或 $RESEQ2GENE_PYTHON 或 python3；同级 bin 需有 lastdb/lastal）
  --pan-workdir DIR    中间文件目录（默认临时目录，跑完即删）
  --pan-pairs INT      并行物种对数（默认自动 min(4, 对数)；lastal 线程=预算/并行度）
  --pan-keep-work      保留中间产物（调试）
  --cpu INT            线程预算（默认全部可用核）
  -v, --verbose        详细日志

产物（TSV 契约 '#pan-orth v1'）:
  sp_a  gene_a  sp_b  gene_b  pident  bits
  无向边按 --species 输入序归一（a<b），全表按 (a, gene_a, b, gene_b) 排序，
  确定性。供 panloci --orth 与 assembly --species --pan-orth 消费。
";

pub const PANLOCI_HELP: &str = "\
reseq2gene panloci — 全局泛基因座：union-find(orth 边 ∪ 种内 dup gang 边)

用法:
  reseq2gene panloci --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \\
      --orth orth.tsv -o loci.tsv [选项]

动机:
  RBH 天生一对一：串联旁系互抢 best hit，跨物种多拷贝关系会断链。dupscan
  掌握种内拷贝，panorth 掌握跨种直系，union-find 把两类边拼成完整的
  pan-locus（同一基因座在各基因组里的全部成员）。locus 编号按成员规范键
  全序分配，与 --species 输入顺序无关（置换不变，可复现）。

选项:
  --species SPEC         与 panorth 相同的物种输入（须同一批物种名）
  --orth PATH            #pan-orth v1 契约（panorth -o 产物）
  -o, --output PATH      输出主表（默认 reseq_panloci.tsv；统计表自动落在
                         同目录同名 .stat.tsv）
  --dup-backend S        gang 后端 internal|jcvi（默认 internal；参数族与
                         dupscan 完全一致：--dup-k/--dup-sketch/
                         --dup-min-jaccard/--dup-window-genes/
                         --dup-window-bp/--dup-tandem-bp/--jcvi-*）
  --cpu INT              线程数（jcvi 后端比对用）
  -v, --verbose          详细日志

产物（TSV 契约 '#pan-loci v1'）:
  locus_id  species  gene  seqid  lo  hi  src(orth|dup|single)
  每成员一行；L 编号置换不变。附表 '#pan-loci-stat v1'：
  locus_id  n_species  n_members  present(sp,逗号)  members(sp:gene;分号)
  ——多态性/PAV 直接可读（n_species < 物种数 = 该物种缺失）。
";

#[derive(Debug)]
pub struct ParseError(pub String);

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::error::Error for ParseError {}

fn split_list(s: &str) -> Vec<PathBuf> {
    s.split(',')
        .map(|x| x.trim())
        .filter(|x| !x.is_empty())
        .map(PathBuf::from)
        .collect()
}

/// 解析大小：123 / 123M / 2G（十进制，G=1e9）。
pub fn parse_size(s: &str) -> Result<u64, ParseError> {
    let t = s.trim();
    let (num, mult) = if let Some(x) = t.strip_suffix(['G', 'g']) {
        (x, 1_000_000_000u64)
    } else if let Some(x) = t.strip_suffix(['M', 'm']) {
        (x, 1_000_000u64)
    } else {
        (t, 1u64)
    };
    let n: u64 = num
        .parse()
        .map_err(|_| ParseError(format!("无法解析大小: {s}")))?;
    n.checked_mul(mult)
        .ok_or_else(|| ParseError(format!("大小溢出: {s}")))
}

impl Config {
    pub fn run_fill_gaps(&self) -> bool {
        self.fill_gaps && (self.fill_gaps_explicit || self.species.is_empty())
    }
    /// 单参考 assembly 默认开局部组装；pan 画布需显式 --local-assemble。
    pub fn run_local_assemble(&self) -> bool {
        self.local_assemble && (self.local_assemble_explicit || self.species.is_empty())
    }
}

pub fn parse_args<I: IntoIterator<Item = String>>(args: I) -> Result<Config, ParseError> {
    let mut cfg = Config::default();
    let mut positional: Vec<PathBuf> = Vec::new();
    let mut it = args.into_iter().peekable();

    // 跳过 argv[0]
    let _ = it.next();

    while let Some(arg) = it.next() {
        let (key, inline_val) = match arg.split_once('=') {
            Some((k, v)) => (k.to_string(), Some(v.to_string())),
            None => (arg.clone(), None),
        };
        let mut next_val = |what: &str| -> Result<String, ParseError> {
            if let Some(v) = inline_val.clone() {
                return Ok(v);
            }
            it.next()
                .ok_or_else(|| ParseError(format!("{what} 缺少取值")))
        };
        match key.as_str() {
            "-h" | "--help" => {
                print!("{ASSEMBLY_HELP}");
                std::process::exit(0);
            }
            "--version" => {
                println!("reseq2gene {}", env!("CARGO_PKG_VERSION"));
                std::process::exit(0);
            }
            "-v" | "--verbose" => cfg.verbose = true,
            "--left" => cfg.left.extend(split_list(&next_val("--left")?)),
            "--right" => cfg.right.extend(split_list(&next_val("--right")?)),
            "--single" => cfg.single.extend(split_list(&next_val("--single")?)),
            "--seq-type" | "--seqType" => {
                let v = next_val("--seq-type")?;
                cfg.seq_type = match v.as_str() {
                    "fq" | "fastq" => SeqType::Fq,
                    "fa" | "fasta" => SeqType::Fa,
                    _ => return Err(ParseError(format!("未知 --seq-type: {v}"))),
                };
            }
            "--k" | "-k" => {
                let v = next_val("--k")?;
                cfg.k = v
                    .parse()
                    .map_err(|_| ParseError(format!("--k 需要整数: {v}")))?;
            }
            "--min-cov" | "--min-kmer-cov" => {
                let v = next_val("--min-cov")?;
                cfg.min_cov = if v == "auto" {
                    None
                } else {
                    Some(
                        v.parse()
                            .map_err(|_| ParseError(format!("--min-cov 需要 auto 或整数: {v}")))?,
                    )
                };
            }
            "--cpu" => {
                let v = next_val("--cpu")?;
                cfg.cpu = v
                    .parse()
                    .map_err(|_| ParseError(format!("--cpu 需要整数: {v}")))?;
            }
            "--max-mem" => {
                cfg.max_mem_bytes = Some(parse_size(&next_val("--max-mem")?)?);
            }
            "-o" | "--output" => cfg.output = PathBuf::from(next_val("--output")?),
            "--gfa" => cfg.gfa = true,
            "--cov-hist" => cfg.cov_hist = true,
            "--no-cleanup" => cfg.no_cleanup = true,
            "--min-tip-len" => {
                let v = next_val("--min-tip-len")?;
                cfg.min_tip_len = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--min-tip-len 需要整数: {v}")))?,
                );
            }
            "--bubble-len" => {
                let v = next_val("--bubble-len")?;
                cfg.bubble_len = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--bubble-len 需要整数: {v}")))?,
                );
            }
            "--bucket-bits" => {
                let v = next_val("--bucket-bits")?;
                cfg.bucket_bits = v
                    .parse()
                    .map_err(|_| ParseError(format!("--bucket-bits 需要整数: {v}")))?;
            }
            "--no-scaffold" => cfg.no_scaffold = true,
            "--no-read-cache" => cfg.no_read_cache = true,
            "--read-cache" => {
                let v = next_val("--read-cache")?;
                cfg.read_cache = match v.as_str() {
                    "auto" => CacheChoice::Auto,
                    "ram" => CacheChoice::Ram,
                    "disk" => CacheChoice::Disk,
                    "none" => CacheChoice::None,
                    other => {
                        return Err(ParseError(format!(
                            "--read-cache 需要 auto|ram|disk|none: {other}"
                        )))
                    }
                };
            }
            "--temp-dir" => cfg.temp_dir = Some(PathBuf::from(next_val("--temp-dir")?)),
            "--contigs" => cfg.contigs = Some(PathBuf::from(next_val("--contigs")?)),
            "--links" => cfg.links = Some(PathBuf::from(next_val("--links")?)),
            "--insert" => {
                let v = next_val("--insert")?;
                cfg.insert = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--insert 需要数值: {v}")))?,
                );
            }
            "--insert-sd" => {
                let v = next_val("--insert-sd")?;
                cfg.insert_sd = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--insert-sd 需要数值: {v}")))?,
                );
            }
            "--scaffold-min-support" => {
                let v = next_val("--scaffold-min-support")?;
                cfg.scaffold_min_support = v
                    .parse()
                    .map_err(|_| ParseError(format!("--scaffold-min-support 需要整数: {v}")))?;
            }
            "--scaffold-max-gap" => {
                let v = next_val("--scaffold-max-gap")?;
                cfg.scaffold_max_gap = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--scaffold-max-gap 需要整数: {v}")))?,
                );
            }
            "--ref" => cfg.reference = Some(PathBuf::from(next_val("--ref")?)),
            "--gff" => cfg.gff = Some(PathBuf::from(next_val("--gff")?)),
            "--flank" => {
                let v = next_val("--flank")?;
                cfg.flank = v
                    .parse()
                    .map_err(|_| ParseError(format!("--flank 需要整数: {v}")))?;
            }
            "--target-seed-k" => {
                let v = next_val("--target-seed-k")?;
                cfg.target_seed_k = v
                    .parse()
                    .map_err(|_| ParseError(format!("--target-seed-k 需要整数: {v}")))?;
            }
            "--target-min-anchors" => {
                let v = next_val("--target-min-anchors")?;
                cfg.target_min_anchors = v
                    .parse()
                    .map_err(|_| ParseError(format!("--target-min-anchors 需要整数: {v}")))?;
            }
            "--target-min-majority" => {
                let v = next_val("--target-min-majority")?;
                cfg.target_min_majority = v
                    .parse()
                    .map_err(|_| ParseError(format!("--target-min-majority 需要数值: {v}")))?;
                cfg.min_majority_set = true;
            }
            "--max-recall" => cfg.max_recall = true,
            "--no-novel" => cfg.no_novel = true,
            "--novel-min-len" => {
                let v = next_val("--novel-min-len")?;
                cfg.novel_min_len = v
                    .parse()
                    .map_err(|_| ParseError(format!("--novel-min-len 需要整数: {v}")))?;
            }
            "--novel-min-orf" => {
                let v = next_val("--novel-min-orf")?;
                cfg.novel_min_orf_aa = v
                    .parse()
                    .map_err(|_| ParseError(format!("--novel-min-orf 需要整数: {v}")))?;
            }
            "--indel-aware-paint" => cfg.indel_aware_paint = true,
            "--no-indel-aware-paint" => cfg.indel_aware_paint = false,
            "--fill-gaps" => {
                cfg.fill_gaps = true;
                cfg.fill_gaps_explicit = true;
            }
            "--no-fill-gaps" => {
                cfg.fill_gaps = false;
                cfg.fill_gaps_explicit = true;
            }
            "--fill-self-anchor" => cfg.fill_self_anchor = true,
            "--fill-ref-bait" => cfg.fill_ref_bait = true,
            "--fill-k" => {
                let v = next_val("--fill-k")?;
                cfg.fill_k = v
                    .parse()
                    .map_err(|_| ParseError(format!("--fill-k 需要整数: {v}")))?;
            }
            "--fill-min-depth" => {
                let v = next_val("--fill-min-depth")?;
                cfg.fill_min_depth = v
                    .parse()
                    .map_err(|_| ParseError(format!("--fill-min-depth 需要整数: {v}")))?;
            }
            "--fill-min-frac" => {
                let v = next_val("--fill-min-frac")?;
                cfg.fill_min_frac = v
                    .parse()
                    .map_err(|_| ParseError(format!("--fill-min-frac 需要数值: {v}")))?;
            }
            "--local-assemble" => {
                cfg.local_assemble = true;
                cfg.local_assemble_explicit = true;
            }
            "--no-local-assemble" => {
                cfg.local_assemble = false;
                cfg.local_assemble_explicit = true;
            }
            "--local-k" => {
                let v = next_val("--local-k")?;
                cfg.local_k = v
                    .parse()
                    .map_err(|_| ParseError(format!("--local-k 需要整数: {v}")))?;
            }
            "--local-min-cov" => {
                let v = next_val("--local-min-cov")?;
                cfg.local_min_cov = v
                    .parse()
                    .map_err(|_| ParseError(format!("--local-min-cov 需要整数: {v}")))?;
            }
            "--local-min-reads" => {
                let v = next_val("--local-min-reads")?;
                cfg.local_min_reads = v
                    .parse()
                    .map_err(|_| ParseError(format!("--local-min-reads 需要整数: {v}")))?;
            }
            "--local-min-contig" => {
                let v = next_val("--local-min-contig")?;
                cfg.local_min_contig = v
                    .parse()
                    .map_err(|_| ParseError(format!("--local-min-contig 需要整数: {v}")))?;
            }
            "--local-max-branch" => {
                let v = next_val("--local-max-branch")?;
                cfg.local_max_branch = v
                    .parse()
                    .map_err(|_| ParseError(format!("--local-max-branch 需要整数: {v}")))?;
            }
            "--polish-reads" => cfg.polish_reads = true,
            "--polish-aligner" => cfg.polish_aligner = next_val("--polish-aligner")?,
            "--minimap2-bin" => cfg.minimap2_bin = next_val("--minimap2-bin")?,
            "--minibwa-bin" => cfg.minibwa_bin = next_val("--minibwa-bin")?,
            "--samtools-bin" => cfg.samtools_bin = next_val("--samtools-bin")?,
            "--polish-min-mq" => {
                let v = next_val("--polish-min-mq")?;
                cfg.polish_min_mq = v
                    .parse()
                    .map_err(|_| ParseError(format!("--polish-min-mq 需要非负整数: {v}")))?;
            }
            "--polish-min-depth" => {
                let v = next_val("--polish-min-depth")?;
                cfg.polish_min_depth = v
                    .parse()
                    .map_err(|_| ParseError(format!("--polish-min-depth 需要正整数: {v}")))?;
            }
            "--polish-call-fract" => {
                let v = next_val("--polish-call-fract")?;
                cfg.polish_call_fract = v
                    .parse()
                    .map_err(|_| ParseError(format!("--polish-call-fract 需要数值: {v}")))?;
            }
            "--polish-threads" => {
                let v = next_val("--polish-threads")?;
                cfg.polish_threads = v
                    .parse()
                    .map_err(|_| ParseError(format!("--polish-threads 需要非负整数: {v}")))?;
            }
            "--protein-k" => {
                let v = next_val("--protein-k")?;
                cfg.protein_k = v
                    .parse()
                    .map_err(|_| ParseError(format!("--protein-k 需要整数: {v}")))?;
            }
            "--pseudo-mode" => {
                let v = next_val("--pseudo-mode")?;
                cfg.pseudo_mode = match v.as_str() {
                    "chrom" => PseudoMode::Chrom,
                    "region" => PseudoMode::Region,
                    _ => return Err(ParseError(format!("未知 --pseudo-mode: {v}"))),
                };
            }
            "--pseudo-pad" => {
                let v = next_val("--pseudo-pad")?;
                cfg.pseudo_pad = v
                    .parse()
                    .map_err(|_| ParseError(format!("--pseudo-pad 需要整数: {v}")))?;
            }
            "--no-purge-alleles" => cfg.no_purge_alleles = true,
            "--allele-min-identity" => {
                let v = next_val("--allele-min-identity")?;
                cfg.allele_min_identity = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-min-identity 需要数值: {v}")))?;
            }
            "--allele-min-overlap" => {
                let v = next_val("--allele-min-overlap")?;
                cfg.allele_min_overlap = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-min-overlap 需要数值: {v}")))?;
            }
            "--allele-min-bp" => {
                let v = next_val("--allele-min-bp")?;
                cfg.allele_min_bp = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-min-bp 需要整数: {v}")))?;
            }
            "--allele-min-complexity" => {
                let v = next_val("--allele-min-complexity")?;
                cfg.allele_min_complexity = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-min-complexity 需要数值: {v}")))?;
            }
            "--allele-max-shift" => {
                let v = next_val("--allele-max-shift")?;
                cfg.allele_max_shift = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-max-shift 需要整数: {v}")))?;
            }
            "--coverage-peak" => {
                let v = next_val("--coverage-peak")?;
                cfg.coverage_peak = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--coverage-peak 需要数值: {v}")))?,
                );
            }
            "--allele-max-cov-frac" => {
                let v = next_val("--allele-max-cov-frac")?;
                cfg.allele_max_cov_frac = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-max-cov-frac 需要数值: {v}")))?;
            }
            "--allele-pair-budget" => {
                let v = next_val("--allele-pair-budget")?;
                cfg.allele_pair_budget = v
                    .parse()
                    .map_err(|_| ParseError(format!("--allele-pair-budget 需要非负整数: {v}")))?;
            }
            "--alt-pseudo" => cfg.alt_pseudo = true,
            "--spliced" => cfg.spliced = true,
            "--no-spliced" => cfg.no_spliced = true,
            "--miniprot-bin" => cfg.miniprot_bin = next_val("--miniprot-bin")?,
            "--spliced-min-contig" => {
                let v = next_val("--spliced-min-contig")?;
                cfg.spliced_min_contig = v
                    .parse()
                    .map_err(|_| ParseError(format!("--spliced-min-contig 需要整数: {v}")))?;
            }
            "--spliced-min-block" => {
                let v = next_val("--spliced-min-block")?;
                cfg.spliced_min_block = v
                    .parse()
                    .map_err(|_| ParseError(format!("--spliced-min-block 需要整数: {v}")))?;
            }
            "--spliced-max-intron" => {
                let v = next_val("--spliced-max-intron")?;
                cfg.spliced_max_intron = v
                    .parse()
                    .map_err(|_| ParseError(format!("--spliced-max-intron 需要整数: {v}")))?;
            }
            "--dup-groups" => cfg.dup_groups = Some(PathBuf::from(next_val("--dup-groups")?)),
            "--dup-backend" => cfg.dup_backend = next_val("--dup-backend")?,
            "--jcvi-python" => cfg.dup_jcvi_python = next_val("--jcvi-python")?,
            "--no-dup-groups" => cfg.no_dup_groups = true,
            "--species" => {
                let tok = next_val("--species")?;
                let sp = parse_species_token(&tok, cfg.species.len())?;
                validate_species_name(&sp.name)?;
                cfg.species.push(sp);
            }
            "--pan-loci" => cfg.pan_loci = Some(PathBuf::from(next_val("--pan-loci")?)),
            "--pan-prune" => cfg.pan_prune = true,
            "--pan-orth" => cfg.pan_orth = Some(PathBuf::from(next_val("--pan-orth")?)),
            "--pan-prune-pident" => {
                let v = next_val("--pan-prune-pident")?;
                cfg.pan_prune_pident = v
                    .parse()
                    .map_err(|_| ParseError(format!("--pan-prune-pident 需要数值: {v}")))?;
            }
            "--pan-anchor" => cfg.pan_anchor = Some(next_val("--pan-anchor")?),
            "--pan-graph-assist" => cfg.pan_graph_assist = true,
            "--pan-graph-assist-min-len" => {
                let v = next_val("--pan-graph-assist-min-len")?;
                cfg.pan_graph_assist_min_len = v
                    .parse()
                    .map_err(|_| ParseError(format!("--pan-graph-assist-min-len 需要整数: {v}")))?;
            }
            "--phase" => cfg.phase = true,
            "--phase-margin" => {
                let v = next_val("--phase-margin")?;
                cfg.phase_margin = v
                    .parse()
                    .map_err(|_| ParseError(format!("--phase-margin 需要数值: {v}")))?;
            }
            "--phase-lineages" => {
                let tok = next_val("--phase-lineages")?;
                cfg.phase_lineages.push(parse_phase_lineage(&tok)?);
            }
            "--ploidy" => {
                let v = next_val("--ploidy")?;
                cfg.ploidy = v
                    .parse()
                    .map_err(|_| ParseError(format!("--ploidy 需要 3–16 的整数: {v}")))?;
            }
            "--ploidy-min-dosage" => {
                let v = next_val("--ploidy-min-dosage")?;
                cfg.ploidy_min_dosage = v
                    .parse()
                    .map_err(|_| ParseError(format!("--ploidy-min-dosage 需要数值: {v}")))?;
            }
            "--ploidy-all" => cfg.ploidy_all = true,
            "--ploidy-genes" => cfg.ploidy_genes = true,
            "--ploidy-regions" => cfg.ploidy_regions = true,
            "--ploidy-ref-allele" => cfg.ploidy_ref_allele = true,
            "--no-ploidy-ref-allele" => cfg.no_ploidy_ref_allele = true,
            "--ploidy-read-ref" => cfg.ploidy_read_ref = true,
            "--ploidy-read-phase" => cfg.ploidy_read_phase = true,
            "--ploidy-pan" => cfg.ploidy_pan = true,
            "--ploidy-top2" => cfg.ploidy_top2 = true,
            "--count-backend" => {
                let v = next_val("--count-backend")?;
                cfg.count_backend = match v.as_str() {
                    "auto" => CountBackend::Auto,
                    "memory" => CountBackend::Memory,
                    "bucket" => CountBackend::Bucket,
                    "sketch" => CountBackend::Sketch,
                    _ => return Err(ParseError(format!("未知 --count-backend: {v}"))),
                };
            }
            "--bf-fpr" => {
                let v = next_val("--bf-fpr")?;
                cfg.bf_fpr = v
                    .parse()
                    .map_err(|_| ParseError(format!("--bf-fpr 需要数值: {v}")))?;
            }
            "--sketch-distinct" => {
                let v = next_val("--sketch-distinct")?;
                cfg.sketch_distinct = Some(
                    v.parse()
                        .map_err(|_| ParseError(format!("--sketch-distinct 需要整数: {v}")))?,
                );
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(ParseError(format!("未知参数: {other}（--help 查看用法）")));
            }
            pos => positional.push(PathBuf::from(pos)),
        }
    }

    // 位置参数：1 个 = 单端；2 个 = 双端 R1 R2。显式 --left/--right/--single
    // 或 --contigs 时不再接受位置参数，避免两种写法混用。
    if !positional.is_empty() {
        if !cfg.left.is_empty()
            || !cfg.right.is_empty()
            || !cfg.single.is_empty()
            || cfg.contigs.is_some()
        {
            return Err(ParseError(
                "位置参数输入不能与 --left/--right/--single/--contigs 同时使用".into(),
            ));
        }
        match positional.len() {
            1 => cfg.single.push(positional.remove(0)),
            2 => {
                let right = positional.pop().unwrap();
                let left = positional.pop().unwrap();
                cfg.left.push(left);
                cfg.right.push(right);
            }
            n => {
                return Err(ParseError(format!(
                    "assembly 最多接受 2 个输入文件（R1 R2），收到 {n} 个"
                )))
            }
        }
    }

    normalize_species(&mut cfg)?;
    validate(&cfg)?;

    let _ = &mut it;
    Ok(cfg)
}

/// Assembly 的 pangenome 输入归一化：单物种 = `--ref/--gff` sugar（默认路径
/// 行为零改动）；多物种要求 `--pan-loci`，并禁与 `--ref/--gff/--dup-groups`
/// 混用（种内 dup 分组默认 auto dupscan）。
fn normalize_species(cfg: &mut Config) -> Result<(), ParseError> {
    // G4 伴侣规则（仓惯例：显式非默认值即视为意图开启，须配主旗标）。
    if !cfg.pan_prune
        && (cfg.pan_orth.is_some()
            || (cfg.pan_prune_pident - 0.95).abs() > f64::EPSILON)
    {
        return Err(ParseError(
            "--pan-orth/--pan-prune-pident 只在 --pan-prune 时有意义".into(),
        ));
    }
    if !cfg.pan_graph_assist && cfg.pan_graph_assist_min_len != 60 {
        return Err(ParseError(
            "--pan-graph-assist-min-len 只在 --pan-graph-assist 时有意义".into(),
        ));
    }
    if cfg.pan_anchor.is_some() && cfg.species.len() < 2 {
        return Err(ParseError(
            "--pan-anchor 需要多参考 --species（普通 pan 代表序列平手也可用）".into(),
        ));
    }
    if cfg.species.is_empty() {
        if cfg.pan_prune {
            return Err(ParseError(
                "--pan-prune 需与多参考 --species 同时使用".into(),
            ));
        }
        if cfg.pan_graph_assist {
            return Err(ParseError(
                "--pan-graph-assist 需与多参考 --species 同时使用".into(),
            ));
        }
        if cfg.phase || !cfg.phase_lineages.is_empty() {
            return Err(ParseError(
                "--phase/--phase-lineages 需与 --species 同时使用".into(),
            ));
        }
        return if cfg.pan_loci.is_some() {
            Err(ParseError("--pan-loci 需与 --species 同时使用".into()))
        } else {
            Ok(())
        };
    }
    if cfg.reference.is_some() || cfg.gff.is_some() {
        return Err(ParseError(
            "--species 与 --ref/--gff 互斥（pangenome 输入统一走 --species）".into(),
        ));
    }
    if cfg.dup_groups.is_some() {
        return Err(ParseError(
            "--species 与 --dup-groups 互斥：多参考的种内分组默认 auto dupscan".into(),
        ));
    }
    if cfg.species.len() > 32 {
        return Err(ParseError(format!(
            "--species 最多 32 个物种: {}",
            cfg.species.len()
        )));
    }
    let mut seen: Vec<&str> = Vec::new();
    for sp in &cfg.species {
        if seen.contains(&sp.name.as_str()) {
            return Err(ParseError(format!("--species 物种名重复: {}", sp.name)));
        }
        seen.push(&sp.name);
    }
    if cfg.species.len() == 1 {
        if cfg.pan_prune {
            return Err(ParseError(
                "--pan-prune 需 ≥2 个 --species（单画布无可裁对象）".into(),
            ));
        }
        if cfg.pan_graph_assist {
            return Err(ParseError(
                "--pan-graph-assist 需 ≥2 个 --species（坟场裁决吃跨画布期望）".into(),
            ));
        }
        if cfg.phase || !cfg.phase_lineages.is_empty() {
            return Err(ParseError(
                "--phase 需 ≥2 个 --species（分相 = 画布间互斥归属）".into(),
            ));
        }
        if cfg.pan_loci.is_some() {
            return Err(ParseError(
                "单物种 --species 走默认路径，--pan-loci 无意义".into(),
            ));
        }
        let sp = cfg.species.pop().unwrap_or_else(|| unreachable!());
        cfg.reference = Some(sp.genome);
        cfg.gff = Some(sp.gff);
        return Ok(());
    }
    if cfg.pan_loci.is_none() {
        return Err(ParseError(
            "多物种 --species 需要 --pan-loci（reseq2gene panloci 的产物）".into(),
        ));
    }
    if let Some(a) = &cfg.pan_anchor {
        if !cfg.species.iter().any(|sp| sp.name == *a) {
            return Err(ParseError(format!("--pan-anchor 未声明的物种: {a}")));
        }
    }
    if cfg.pan_prune && cfg.pan_orth.is_none() {
        return Err(ParseError(
            "--pan-prune 需要 --pan-orth（分箱的身份源：#pan-orth v1 含 pident）".into(),
        ));
    }
    if cfg.phase && cfg.species.len() > 8 {
        return Err(ParseError(format!(
            "--phase 最多 8 个物种: {}",
            cfg.species.len()
        )));
    }
    if !cfg.phase
        && (!cfg.phase_lineages.is_empty() || (cfg.phase_margin - 2.0).abs() > f64::EPSILON)
    {
        return Err(ParseError(
            "--phase-margin/--phase-lineages 仅在 --phase 时有意义".into(),
        ));
    }
    let mut lin_seen: Vec<&str> = Vec::new();
    for (name, members) in &cfg.phase_lineages {
        if lin_seen.contains(&name.as_str()) {
            return Err(ParseError(format!("--phase-lineages 系名重复: {name}")));
        }
        lin_seen.push(name);
        for m in members {
            if !cfg.species.iter().any(|sp| sp.name == *m) {
                return Err(ParseError(format!(
                    "--phase-lineages {name}: 未声明的物种 {m}"
                )));
            }
        }
    }
    Ok(())
}

/// 物种名直接进产物文件名（out.<sp>.target_*）：禁路径分隔符、空白、控制符
/// 与 `.`/`-` 前缀。
pub(crate) fn validate_species_name(name: &str) -> Result<(), ParseError> {
    let ok = !name.is_empty()
        && !name.starts_with('.')
        && !name.starts_with('-')
        && !name.contains('/')
        && !name.contains('\\')
        && !name.chars().any(|c| c.is_whitespace() || c.is_control());
    if ok {
        Ok(())
    } else {
        Err(ParseError(format!(
            "非法物种名（禁路径分隔符/空白/. 前缀）: {name}"
        )))
    }
}

/// 解析 `reseq2gene <assembly|predict> ...`。
///
/// 为兼容旧版单命令用法，若第一个 token 是选项（以 `-` 开头），按 `assembly`
/// 处理。
pub fn parse_cli<I: IntoIterator<Item = String>>(args: I) -> Result<Cli, ParseError> {
    let mut it = args.into_iter();
    let _ = it.next(); // argv[0]

    let Some(first) = it.next() else {
        print!("{TOP_HELP}");
        std::process::exit(0);
    };

    match first.as_str() {
        "-h" | "--help" => {
            print!("{TOP_HELP}");
            std::process::exit(0);
        }
        "--version" => {
            println!("reseq2gene {}", env!("CARGO_PKG_VERSION"));
            std::process::exit(0);
        }
        "assembly" => {
            let rest: Vec<String> = it.collect();
            let cfg = parse_args(
                std::iter::once("reseq2gene".to_string()).chain(rest),
            )?;
            if cfg.species.is_empty() && (cfg.reference.is_none() || cfg.gff.is_none()) {
                return Err(ParseError(
                    "assembly 需要同时提供近缘种参考基因组 --ref 与注释 --gff（多参考用 --species + --pan-loci）".into(),
                ));
            }
            Ok(Cli::Assembly(Box::new(cfg)))
        }
        "predict" => Ok(Cli::Predict(Box::new(parse_predict_args(it)?))),
        "dupscan" => Ok(Cli::Dupscan(Box::new(parse_dupscan_args(it)?))),
        "panorth" => Ok(Cli::Panorth(Box::new(parse_panorth_args(it)?))),
        "panloci" => Ok(Cli::Panloci(Box::new(parse_panloci_args(it)?))),
        other if other.starts_with('-') => {
            // 旧用法：reseq2gene --left ... / reseq2gene --single ...
            let rest: Vec<String> = std::iter::once(other.to_string()).chain(it).collect();
            let cfg = parse_args(
                std::iter::once("reseq2gene".to_string()).chain(rest),
            )?;
            Ok(Cli::Assembly(Box::new(cfg)))
        }
        other => Err(ParseError(format!(
            "未知子命令: {other}（可用: assembly, predict, dupscan, panorth, panloci；--help 查看用法）"
        ))),
    }
}

fn parse_predict_args<I: IntoIterator<Item = String>>(
    args: I,
) -> Result<PredictConfig, ParseError> {
    let mut cfg = PredictConfig::default();
    let mut positional: Vec<PathBuf> = Vec::new();
    let mut it = args.into_iter().peekable();

    while let Some(arg) = it.next() {
        let (key, inline_val) = match arg.split_once('=') {
            Some((k, v)) => (k.to_string(), Some(v.to_string())),
            None => (arg.clone(), None),
        };
        let mut next_val = |what: &str| -> Result<String, ParseError> {
            if let Some(v) = inline_val.clone() {
                return Ok(v);
            }
            it.next()
                .ok_or_else(|| ParseError(format!("{what} 缺少取值")))
        };
        match key.as_str() {
            "-h" | "--help" => {
                print!("{PREDICT_HELP}");
                std::process::exit(0);
            }
            "--version" => {
                println!("reseq2gene {}", env!("CARGO_PKG_VERSION"));
                std::process::exit(0);
            }
            "--pseudo" => cfg.pseudo = Some(PathBuf::from(next_val("--pseudo")?)),
            "--manifest" => cfg.manifest = Some(PathBuf::from(next_val("--manifest")?)),
            "--ref-gff" | "--gff" => cfg.ref_gff = Some(PathBuf::from(next_val("--ref-gff")?)),
            "--outdir" | "-o" => cfg.outdir = Some(PathBuf::from(next_val("--outdir")?)),
            "--species" => cfg.species = next_val("--species")?,
            "--threads" | "--cpu" => {
                let v = next_val("--threads")?;
                cfg.threads = v
                    .parse()
                    .map_err(|_| ParseError(format!("--threads 需要整数: {v}")))?;
            }
            "--max-genes" => {
                let v = next_val("--max-genes")?;
                cfg.max_genes = v
                    .parse()
                    .map_err(|_| ParseError(format!("--max-genes 需要整数: {v}")))?;
            }
            "--min-covered" => {
                let v = next_val("--min-covered")?;
                cfg.min_covered = v
                    .parse()
                    .map_err(|_| ParseError(format!("--min-covered 需要数值: {v}")))?;
            }
            "--min-identity" => {
                let v = next_val("--min-identity")?;
                cfg.min_identity = v
                    .parse()
                    .map_err(|_| ParseError(format!("--min-identity 需要数值: {v}")))?;
            }
            "--min-gene-len" => {
                let v = next_val("--min-gene-len")?;
                cfg.min_gene_len = v
                    .parse()
                    .map_err(|_| ParseError(format!("--min-gene-len 需要整数: {v}")))?;
            }
            "--min-placements" => {
                let v = next_val("--min-placements")?;
                cfg.min_placements = v
                    .parse()
                    .map_err(|_| ParseError(format!("--min-placements 需要整数: {v}")))?;
            }
            "--allow-pe-only" => cfg.allow_pe_only = true,
            "--pad" => {
                let v = next_val("--pad")?;
                cfg.pad = v
                    .parse()
                    .map_err(|_| ParseError(format!("--pad 需要整数: {v}")))?;
            }
            "--min-protein-aa" => {
                let v = next_val("--min-protein-aa")?;
                cfg.min_protein_aa = v
                    .parse()
                    .map_err(|_| ParseError(format!("--min-protein-aa 需要整数: {v}")))?;
            }
            "--no-orf-filter" => cfg.no_orf_filter = true,
            "--force" => cfg.force = true,
            "--skip-train" => cfg.skip_train = true,
            "--skip-predict" => cfg.skip_predict = true,
            "--python" => cfg.python = Some(PathBuf::from(next_val("--python")?)),
            other if other.starts_with('-') && other != "-" => {
                return Err(ParseError(format!(
                    "predict 未知参数: {other}（--help 查看用法）"
                )));
            }
            pos => positional.push(PathBuf::from(pos)),
        }
    }

    if positional.len() > 1 {
        return Err(ParseError(format!(
            "predict 只接受 1 个位置参数（assembly 输出），收到 {} 个",
            positional.len()
        )));
    }
    cfg.assembly = positional.into_iter().next();

    if cfg.ref_gff.is_none() {
        return Err(ParseError("predict 需要 --ref-gff（参考 GFF3/GTF）".into()));
    }
    if cfg.assembly.is_none() && cfg.pseudo.is_none() {
        return Err(ParseError(
            "predict 需要 assembly 输出路径，或用 --pseudo/--manifest 显式指定输入".into(),
        ));
    }
    if cfg.assembly.is_none() && cfg.pseudo.is_some() && cfg.manifest.is_none() {
        return Err(ParseError("只用 --pseudo 时需要同时提供 --manifest".into()));
    }
    if cfg.threads == 0 {
        return Err(ParseError("--threads 必须 ≥1".into()));
    }
    if cfg.max_genes > 100_000 {
        return Err(ParseError("--max-genes 过大（上限 100000）".into()));
    }
    if !(cfg.min_covered >= 0.0 && cfg.min_covered <= 1.0) {
        return Err(ParseError("--min-covered 必须在 [0,1]".into()));
    }
    if !(cfg.min_identity >= 0.0 && cfg.min_identity <= 1.0) {
        return Err(ParseError("--min-identity 必须在 [0,1]".into()));
    }
    if cfg.pad > 1_000_000 {
        return Err(ParseError("--pad 不能超过 1,000,000".into()));
    }
    if cfg.force && cfg.skip_train {
        return Err(ParseError(
            "--force 与 --skip-train 不能同时使用（--force 会重建模型）".into(),
        ));
    }
    Ok(cfg)
}

fn parse_dupscan_args<I: IntoIterator<Item = String>>(args: I) -> Result<DupConfig, ParseError> {
    let mut cfg = DupConfig::default();
    let mut it = args.into_iter().peekable();

    while let Some(arg) = it.next() {
        let (key, inline_val) = match arg.split_once('=') {
            Some((k, v)) => (k.to_string(), Some(v.to_string())),
            None => (arg.clone(), None),
        };
        let mut next_val = |what: &str| -> Result<String, ParseError> {
            if let Some(v) = inline_val.clone() {
                return Ok(v);
            }
            it.next()
                .ok_or_else(|| ParseError(format!("{what} 缺少取值")))
        };
        let num = |what: &str, v: String| -> Result<usize, ParseError> {
            v.parse()
                .map_err(|_| ParseError(format!("{what} 需要整数: {v}")))
        };
        match key.as_str() {
            "-h" | "--help" => {
                print!("{DUPSCAN_HELP}");
                std::process::exit(0);
            }
            "--version" => {
                println!("reseq2gene {}", env!("CARGO_PKG_VERSION"));
                std::process::exit(0);
            }
            "-v" | "--verbose" => cfg.verbose = true,
            "--ref" | "--reference" => cfg.reference = PathBuf::from(next_val("--ref")?),
            "--gff" => cfg.gff = PathBuf::from(next_val("--gff")?),
            "-o" | "--output" => cfg.output = PathBuf::from(next_val("-o")?),
            "--dup-k" => cfg.k = num("--dup-k", next_val("--dup-k")?)?,
            "--dup-sketch" => cfg.sketch = num("--dup-sketch", next_val("--dup-sketch")?)?,
            "--dup-min-jaccard" => {
                let v = next_val("--dup-min-jaccard")?;
                cfg.min_jaccard = v
                    .parse()
                    .map_err(|_| ParseError(format!("--dup-min-jaccard 需要数值: {v}")))?;
            }
            "--dup-window-genes" => {
                cfg.window_genes = num("--dup-window-genes", next_val("--dup-window-genes")?)?
            }
            "--dup-window-bp" => {
                cfg.window_bp = num("--dup-window-bp", next_val("--dup-window-bp")?)? as i64
            }
            "--dup-tandem-bp" => {
                cfg.tandem_bp = num("--dup-tandem-bp", next_val("--dup-tandem-bp")?)? as i64
            }
            "--cpu" => cfg.cpu = num("--cpu", next_val("--cpu")?)?,
            "--backend" => {
                let v = next_val("--backend")?;
                if v != "internal" && v != "jcvi" {
                    return Err(ParseError(format!("--backend 取 internal|jcvi: {v}")));
                }
                cfg.backend = v;
            }
            "--jcvi-python" => cfg.jcvi_python = next_val("--jcvi-python")?,
            "--jcvi-workdir" => cfg.jcvi_workdir = Some(PathBuf::from(next_val("--jcvi-workdir")?)),
            "--jcvi-nmax" => cfg.jcvi_nmax = num("--jcvi-nmax", next_val("--jcvi-nmax")?)?,
            "--jcvi-percent-overlap" => {
                cfg.jcvi_percent_overlap = num(
                    "--jcvi-percent-overlap",
                    next_val("--jcvi-percent-overlap")?,
                )? as u32
            }
            "--jcvi-evalue" => cfg.jcvi_evalue = next_val("--jcvi-evalue")?,
            "--jcvi-keep-work" => cfg.jcvi_keep_work = true,
            other => {
                return Err(ParseError(format!(
                    "dupscan 未知选项: {other}（dupscan --help 查看用法）"
                )))
            }
        }
    }

    if cfg.reference.as_os_str().is_empty() || cfg.gff.as_os_str().is_empty() {
        return Err(ParseError("dupscan 需要同时提供 --ref 与 --gff".into()));
    }
    if cfg.k < 4 || cfg.k > 31 {
        return Err(ParseError(format!("--dup-k 必须在 [4,31]: {}", cfg.k)));
    }
    if cfg.sketch < 8 {
        return Err(ParseError(format!("--dup-sketch 至少 8: {}", cfg.sketch)));
    }
    Ok(cfg)
}

fn parse_panorth_args<I: IntoIterator<Item = String>>(args: I) -> Result<PanConfig, ParseError> {
    let mut cfg = PanConfig::default();
    let mut it = args.into_iter().peekable();

    while let Some(arg) = it.next() {
        let (key, inline_val) = match arg.split_once('=') {
            Some((k, v)) if k.starts_with("--") || k.starts_with('-') => {
                (k.to_string(), Some(v.to_string()))
            }
            _ => (arg.clone(), None),
        };
        let mut next_val = |what: &str| -> Result<String, ParseError> {
            if let Some(v) = inline_val.clone() {
                return Ok(v);
            }
            it.next()
                .ok_or_else(|| ParseError(format!("{what} 缺少取值")))
        };
        let num = |what: &str, v: String| -> Result<usize, ParseError> {
            v.parse()
                .map_err(|_| ParseError(format!("{what} 需要整数: {v}")))
        };
        match key.as_str() {
            "-h" | "--help" => {
                print!("{PANORTH_HELP}");
                std::process::exit(0);
            }
            "--version" => {
                println!("reseq2gene {}", env!("CARGO_PKG_VERSION"));
                std::process::exit(0);
            }
            "-v" | "--verbose" => cfg.verbose = true,
            // 注意：--species 的值自带 '='（NAME=FA:GFF），所以这里不能用
            // 统一的 key=value 拆分——上面 split_once 已把 "--species=A=x" 拆成
            // key="--species"、值 "A=x"；"--species A=x" 则整串进 it。
            "--species" => {
                let tok = next_val("--species")?;
                cfg.species
                    .push(parse_species_token(&tok, cfg.species.len())?);
            }
            "-o" | "--output" => cfg.output = PathBuf::from(next_val("-o")?),
            "--rbh-min-id" => {
                let v = next_val("--rbh-min-id")?;
                cfg.min_id = v
                    .parse()
                    .map_err(|_| ParseError(format!("--rbh-min-id 需要数值: {v}")))?;
            }
            "--pan-evalue" => cfg.evalue = next_val("--pan-evalue")?,
            "--pan-python" => cfg.python = next_val("--pan-python")?,
            "--pan-workdir" => cfg.workdir = Some(PathBuf::from(next_val("--pan-workdir")?)),
            "--pan-pairs" => cfg.parallel_pairs = num("--pan-pairs", next_val("--pan-pairs")?)?,
            "--pan-keep-work" => cfg.keep_work = true,
            "--cpu" => cfg.cpu = num("--cpu", next_val("--cpu")?)?,
            other => {
                return Err(ParseError(format!(
                    "panorth 未知选项: {other}（panorth --help 查看用法）"
                )))
            }
        }
    }

    if cfg.species.len() < 2 {
        return Err(ParseError(format!(
            "panorth 需要至少 2 个 --species（实得 {}）",
            cfg.species.len()
        )));
    }
    if cfg.species.len() > 32 {
        return Err(ParseError(format!(
            "panorth 物种数上限 32: {}",
            cfg.species.len()
        )));
    }
    let mut seen: std::collections::HashSet<&str> = std::collections::HashSet::new();
    for s in &cfg.species {
        if !seen.insert(s.name.as_str()) {
            return Err(ParseError(format!("物种名重复: {}", s.name)));
        }
    }
    if !(cfg.min_id >= 0.0 && cfg.min_id <= 100.0) {
        return Err(ParseError(format!(
            "--rbh-min-id 必须在 [0,100]: {}",
            cfg.min_id
        )));
    }
    if cfg.cpu == 0 {
        return Err(ParseError("--cpu 必须 ≥1".into()));
    }
    Ok(cfg)
}

fn parse_panloci_args<I: IntoIterator<Item = String>>(
    args: I,
) -> Result<PanlociConfig, ParseError> {
    let mut cfg = PanlociConfig::default();
    let mut it = args.into_iter().peekable();

    while let Some(arg) = it.next() {
        let (key, inline_val) = match arg.split_once('=') {
            Some((k, v)) if k.starts_with('-') => (k.to_string(), Some(v.to_string())),
            _ => (arg.clone(), None),
        };
        let mut next_val = |what: &str| -> Result<String, ParseError> {
            if let Some(v) = inline_val.clone() {
                return Ok(v);
            }
            it.next()
                .ok_or_else(|| ParseError(format!("{what} 缺少取值")))
        };
        let num = |what: &str, v: String| -> Result<usize, ParseError> {
            v.parse()
                .map_err(|_| ParseError(format!("{what} 需要整数: {v}")))
        };
        match key.as_str() {
            "-h" | "--help" => {
                print!("{PANLOCI_HELP}");
                std::process::exit(0);
            }
            "--version" => {
                println!("reseq2gene {}", env!("CARGO_PKG_VERSION"));
                std::process::exit(0);
            }
            "-v" | "--verbose" => cfg.verbose = true,
            "--species" => {
                let tok = next_val("--species")?;
                cfg.species
                    .push(parse_species_token(&tok, cfg.species.len())?);
            }
            "--orth" => cfg.orth = PathBuf::from(next_val("--orth")?),
            "-o" | "--output" => cfg.output = PathBuf::from(next_val("-o")?),
            "--dup-backend" | "--backend" => {
                let v = next_val("--backend")?;
                if v != "internal" && v != "jcvi" {
                    return Err(ParseError(format!("--backend 取 internal|jcvi: {v}")));
                }
                cfg.backend = v;
            }
            "--dup-k" => cfg.k = num("--dup-k", next_val("--dup-k")?)?,
            "--dup-sketch" => cfg.sketch = num("--dup-sketch", next_val("--dup-sketch")?)?,
            "--dup-min-jaccard" => {
                let v = next_val("--dup-min-jaccard")?;
                cfg.min_jaccard = v
                    .parse()
                    .map_err(|_| ParseError(format!("--dup-min-jaccard 需要数值: {v}")))?;
            }
            "--dup-window-genes" => {
                cfg.window_genes = num("--dup-window-genes", next_val("--dup-window-genes")?)?
            }
            "--dup-window-bp" => {
                cfg.window_bp = num("--dup-window-bp", next_val("--dup-window-bp")?)? as i64
            }
            "--dup-tandem-bp" => {
                cfg.tandem_bp = num("--dup-tandem-bp", next_val("--dup-tandem-bp")?)? as i64
            }
            "--jcvi-python" => cfg.jcvi_python = next_val("--jcvi-python")?,
            "--jcvi-workdir" => cfg.jcvi_workdir = Some(PathBuf::from(next_val("--jcvi-workdir")?)),
            "--jcvi-nmax" => cfg.jcvi_nmax = num("--jcvi-nmax", next_val("--jcvi-nmax")?)?,
            "--jcvi-percent-overlap" => {
                cfg.jcvi_percent_overlap = num(
                    "--jcvi-percent-overlap",
                    next_val("--jcvi-percent-overlap")?,
                )? as u32
            }
            "--jcvi-evalue" => cfg.jcvi_evalue = next_val("--jcvi-evalue")?,
            "--jcvi-keep-work" => cfg.jcvi_keep_work = true,
            "--cpu" => cfg.cpu = num("--cpu", next_val("--cpu")?)?,
            other => {
                return Err(ParseError(format!(
                    "panloci 未知选项: {other}（panloci --help 查看用法）"
                )))
            }
        }
    }

    if cfg.species.len() < 2 {
        return Err(ParseError(format!(
            "panloci 需要至少 2 个 --species（实得 {}）",
            cfg.species.len()
        )));
    }
    if cfg.orth.as_os_str().is_empty() {
        return Err(ParseError("panloci 需要 --orth（panorth 产物契约）".into()));
    }
    if cfg.k < 4 || cfg.k > 31 {
        return Err(ParseError(format!("--dup-k 必须在 [4,31]: {}", cfg.k)));
    }
    if cfg.sketch < 8 {
        return Err(ParseError(format!("--dup-sketch 必须 ≥8: {}", cfg.sketch)));
    }
    if cfg.cpu == 0 {
        return Err(ParseError("--cpu 必须 ≥1".into()));
    }
    Ok(cfg)
}

fn validate(cfg: &Config) -> Result<(), ParseError> {
    if cfg.k < 1 || cfg.k > 31 {
        return Err(ParseError(format!("k 必须在 [1,31]: {}", cfg.k)));
    }
    if cfg.bucket_bits < 2 || cfg.bucket_bits > 12 {
        return Err(ParseError(format!(
            "--bucket-bits 必须在 [2,12]: {}",
            cfg.bucket_bits
        )));
    }
    if cfg.cpu == 0 {
        return Err(ParseError("--cpu 必须 ≥1".into()));
    }
    if let Some(m) = cfg.insert {
        if !m.is_finite() || m <= 0.0 {
            return Err(ParseError("--insert 必须 > 0".into()));
        }
    }
    if let Some(sd) = cfg.insert_sd {
        if !sd.is_finite() || sd < 0.0 {
            return Err(ParseError("--insert-sd 必须 ≥0".into()));
        }
    }
    if cfg.scaffold_min_support == 0 {
        return Err(ParseError("--scaffold-min-support 必须 ≥1".into()));
    }
    if let Some(g) = cfg.scaffold_max_gap {
        if g < 0 {
            return Err(ParseError("--scaffold-max-gap 必须 ≥0".into()));
        }
    }
    if cfg.reference.is_some() != cfg.gff.is_some() {
        return Err(ParseError("基因区提取需要同时提供 --ref 与 --gff".into()));
    }
    if cfg.flank < 0 {
        return Err(ParseError("--flank 必须 ≥0".into()));
    }
    if cfg.target_seed_k < 1 || cfg.target_seed_k > 31 {
        return Err(ParseError("--target-seed-k 必须在 [1,31]".into()));
    }
    if cfg.target_min_anchors == 0 {
        return Err(ParseError("--target-min-anchors 必须 ≥1".into()));
    }
    if !(cfg.target_min_majority > 0.0 && cfg.target_min_majority <= 1.0) {
        return Err(ParseError("--target-min-majority 必须在 (0,1]".into()));
    }
    if cfg.protein_k != 0 && !(2..=12).contains(&cfg.protein_k) {
        return Err(ParseError("--protein-k 必须为 0（关闭）或 [2,12]".into()));
    }
    if cfg.fill_k != 0 && !(1..=31).contains(&cfg.fill_k) {
        return Err(ParseError(
            "--fill-k 必须为 0（跟随 target-seed-k）或 [1,31]".into(),
        ));
    }
    if cfg.fill_min_depth == 0 {
        return Err(ParseError("--fill-min-depth 必须 ≥1".into()));
    }
    if !(cfg.fill_min_frac > 0.0 && cfg.fill_min_frac <= 1.0) {
        return Err(ParseError("--fill-min-frac 必须在 (0,1]".into()));
    }
    if cfg.local_k < 1 || cfg.local_k > 31 {
        return Err(ParseError("--local-k 必须在 [1,31]".into()));
    }
    if cfg.local_min_cov == 0 {
        return Err(ParseError("--local-min-cov 必须 ≥1".into()));
    }
    if cfg.local_min_reads == 0 {
        return Err(ParseError("--local-min-reads 必须 ≥1".into()));
    }
    if !cfg.phase_margin.is_finite() || cfg.phase_margin < 1.0 || cfg.phase_margin > 100.0 {
        return Err(ParseError(format!(
            "--phase-margin 必须在 [1,100]: {}",
            cfg.phase_margin
        )));
    }
    // --ploidy：倍性召回（范围 / 配套选项挂靠 / 与 --phase 互斥 / 参考形态）。
    if cfg.ploidy != 0 && !(3..=16).contains(&cfg.ploidy) {
        return Err(ParseError(format!(
            "--ploidy 必须在 [3,16]（二倍体即默认管线）: {}",
            cfg.ploidy
        )));
    }
    if !cfg.ploidy_min_dosage.is_finite() || !(0.1..=0.9).contains(&cfg.ploidy_min_dosage) {
        return Err(ParseError(format!(
            "--ploidy-min-dosage 必须在 [0.1,0.9]: {}",
            cfg.ploidy_min_dosage
        )));
    }
    if cfg.ploidy_all && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-all 须配 --ploidy：全量等位序列来自多倍体位点召回，二倍体默认管线没有多等位池"
                .into(),
        ));
    }
    if cfg.ploidy_genes && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-genes 须配 --ploidy：基因级判定来自多倍体位点召回，二倍体默认管线没有多等位池"
                .into(),
        ));
    }
    if cfg.ploidy_regions && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-regions 须配 --ploidy：区域级旧视图来自多倍体位点召回，二倍体默认管线没有多等位池"
                .into(),
        ));
    }
    if cfg.ploidy_ref_allele && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-ref-allele 须配 --ploidy：参考同源池考据服务多倍体位点召回，二倍体默认管线没有多等位池"
                .into(),
        ));
    }
    if cfg.ploidy_ref_allele && cfg.no_ploidy_ref_allele {
        return Err(ParseError(
            "--ploidy-ref-allele 与 --no-ploidy-ref-allele 矛盾：参考同源池考据已默认开启，关闭只用 --no-ploidy-ref-allele"
                .into(),
        ));
    }
    if cfg.no_ploidy_ref_allele && cfg.ploidy == 0 {
        return Err(ParseError(
            "--no-ploidy-ref-allele 须配 --ploidy： 关闭参考同源池考据只在多倍体召回中 meaningful"
                .into(),
        ));
    }
    if cfg.ploidy_read_ref && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-read-ref 须配 --ploidy：read-backed 参考等位 fallback 来自多倍体位点召回，二倍体默认管线没有多等位池"
                .into(),
        ));
    }
    if cfg.fill_self_anchor && !cfg.run_fill_gaps() {
        return Err(ParseError(
            "--fill-self-anchor 须配 --fill-gaps：自锚定是补洞阶段的锚定来源选项（pan 画布须显式给 --fill-gaps）"
                .into(),
        ));
    }
    if cfg.fill_self_anchor && cfg.phase {
        return Err(ParseError(
            "--fill-self-anchor 与 --phase 互斥：自锚定迭代补洞的分相候选缓存口径不同，请分开运行".into(),
        ));
    }
    if cfg.fill_ref_bait && !cfg.fill_self_anchor {
        return Err(ParseError(
            "--fill-ref-bait 须配 --fill-self-anchor：它是自锚定无命中时的回退开关".into(),
        ));
    }
    if cfg.ploidy_read_ref && !cfg.run_fill_gaps() {
        return Err(ParseError(
            "--ploidy-read-ref 须配 --fill-gaps：复用补洞阶段的锚定 reads 逐列 pileup，未开补洞没有 read 列计数（pan 画布须显式给 --fill-gaps）"
                .into(),
        ));
    }
    if cfg.ploidy_read_ref && cfg.ploidy_regions {
        return Err(ParseError(
            "--ploidy-read-ref 仅支持默认基因级视图；与 --ploidy-regions 互斥".into(),
        ));
    }
    if cfg.ploidy_read_ref && cfg.no_ploidy_ref_allele {
        return Err(ParseError(
            "--ploidy-read-ref 与 --no-ploidy-ref-allele 矛盾：read-backed 是参考同源池考据的 fallback，关闭考据时无意义".into(),
        ));
    }
    if cfg.ploidy_read_phase && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-read-phase 须配 --ploidy：read-backed 组件分相只服务多倍体位点召回".into(),
        ));
    }
    if cfg.ploidy_read_phase && !cfg.run_local_assemble() {
        return Err(ParseError(
            "--ploidy-read-phase 须配 --local-assemble：复用其按 region 分箱的 reads 作连锁证据"
                .into(),
        ));
    }
    if cfg.ploidy_read_phase && cfg.ploidy_regions {
        return Err(ParseError(
            "--ploidy-read-phase 仅支持默认基因级视图；与 --ploidy-regions 互斥".into(),
        ));
    }
    if cfg.ploidy_pan && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-pan 须配 --ploidy：pan 联合多倍体召回只在多倍体模式下生效".into(),
        ));
    }
    if cfg.ploidy_pan && cfg.species.len() < 2 {
        return Err(ParseError(
            "--ploidy-pan 须配 ≥2 个 --species（跨画布 anchors 联合判定）".into(),
        ));
    }
    if cfg.ploidy_pan && cfg.ploidy_regions {
        return Err(ParseError(
            "--ploidy-pan 仅支持默认基因级视图；与 --ploidy-regions 互斥".into(),
        ));
    }
    if cfg.ploidy_pan && cfg.ploidy_read_ref {
        return Err(ParseError(
            "--ploidy-pan 暂不支持与 --ploidy-read-ref 组合（跨画布 read 列坐标不同）".into(),
        ));
    }
    if cfg.ploidy_pan && cfg.ploidy_read_phase {
        return Err(ParseError(
            "--ploidy-pan 暂不支持与 --ploidy-read-phase 组合".into(),
        ));
    }
    if cfg.ploidy_genes && cfg.ploidy_regions {
        return Err(ParseError(
            "--ploidy-genes 与 --ploidy-regions 矛盾：基因级已默认，区域级是旧视图，只能二选一"
                .into(),
        ));
    }
    if cfg.ploidy_top2 && cfg.ploidy == 0 {
        return Err(ParseError(
            "--ploidy-top2 须配 --ploidy：top2 是多倍体召回的代表视图，二倍体默认管线没有多等位挑选池"
                .into(),
        ));
    }
    // 拼接收纳（G3 起默认开启）：--no-spliced 为唯一逃生口，--spliced 兼容
    // no-op；通道不活跃（被关或无标注来源）时伴随参数无效——严格报错不静默，
    // 制式照关闭前"伴随旗标须先开主旗标"的仓惯例，只是方向反转。
    if cfg.spliced && cfg.no_spliced {
        return Err(ParseError(
            "--spliced 与 --no-spliced 矛盾：拼接收纳已默认开启，关闭只用 --no-spliced".into(),
        ));
    }
    let spliced_has_ann = cfg.gff.is_some() || !cfg.species.is_empty();
    if cfg.spliced && !spliced_has_ann {
        return Err(ParseError(
            "--spliced 需要注释来源：单参考用 --ref+--gff，或 --species NAME=GENOME:GFF；de novo 模式收纳不适用，旗标可整体省略".into(),
        ));
    }
    let spliced_companions = cfg.miniprot_bin != "miniprot"
        || cfg.spliced_min_contig != 300
        || cfg.spliced_min_block != 24
        || cfg.spliced_max_intron != 200_000;
    if spliced_companions && (cfg.no_spliced || !spliced_has_ann) {
        return Err(ParseError(
            "--miniprot-bin/--spliced-min-*/--spliced-max-intron 只在拼接收纳活跃时有意义（需 --gff/--species 且未被 --no-spliced 关闭）"
                .into(),
        ));
    }
    if !(100..=1_000_000).contains(&cfg.spliced_min_contig) {
        return Err(ParseError(format!(
            "--spliced-min-contig 必须在 [100,1000000]: {}",
            cfg.spliced_min_contig
        )));
    }
    if !(6..=100_000).contains(&cfg.spliced_min_block) {
        return Err(ParseError(format!(
            "--spliced-min-block 必须在 [6,100000]: {}",
            cfg.spliced_min_block
        )));
    }
    if !(1_000..=5_000_000).contains(&cfg.spliced_max_intron) {
        return Err(ParseError(format!(
            "--spliced-max-intron 必须在 [1000,5000000]: {}",
            cfg.spliced_max_intron
        )));
    }
    if !cfg.pan_prune_pident.is_finite() || !(0.5..=1.0).contains(&cfg.pan_prune_pident) {
        return Err(ParseError(format!(
            "--pan-prune-pident 必须在 [0.5,1.0]: {}",
            cfg.pan_prune_pident
        )));
    }
    if cfg.pan_prune && (cfg.phase || cfg.ploidy != 0) {
        return Err(ParseError(
            "--pan-prune 与 --phase/--ploidy 互斥：分类层吃每画布完整摆放证据，裁剪画布会造出假 0ofN / 假剂量"
                .into(),
        ));
    }
    if cfg.pan_graph_assist && (cfg.pan_prune || cfg.phase || cfg.ploidy != 0) {
        return Err(ParseError(
            "--pan-graph-assist 首版与 --pan-prune/--phase/--ploidy 互斥：坟场裁决要每画布完整摆放证据，\
             且与分相/剂量的重走管线交叉未定义（后轮再放）"
                .into(),
        ));
    }
    if cfg.pan_graph_assist && cfg.pan_graph_assist_min_len < 1 {
        return Err(ParseError("--pan-graph-assist-min-len 必须 ≥1".into()));
    }
    if cfg.phase && cfg.ploidy != 0 {
        return Err(ParseError(
            "--phase（跨画布互斥归属）与 --ploidy（同画布倍性召回）互斥".into(),
        ));
    }
    if cfg.ploidy == 0 && (cfg.ploidy_min_dosage - 0.6).abs() > f64::EPSILON {
        return Err(ParseError(
            "--ploidy-min-dosage 仅在 --ploidy 时有意义".into(),
        ));
    }
    if cfg.ploidy != 0 && cfg.species.is_empty() && (cfg.reference.is_none() || cfg.gff.is_none()) {
        return Err(ParseError(
            "--ploidy 需要 --ref/--gff（单参考）或多画布 --species（锚点）".into(),
        ));
    }
    if cfg.local_min_contig < 1 {
        return Err(ParseError("--local-min-contig 必须 ≥1".into()));
    }
    if cfg.local_max_branch == 0 {
        return Err(ParseError("--local-max-branch 必须 ≥1".into()));
    }
    if cfg.polish_aligner != "minimap2" && cfg.polish_aligner != "minibwa" {
        return Err(ParseError(format!(
            "--polish-aligner 取 minimap2|minibwa: {}",
            cfg.polish_aligner
        )));
    }
    if cfg.polish_min_mq > 255 {
        return Err(ParseError("--polish-min-mq 必须在 [0,255]".into()));
    }
    if cfg.polish_min_depth == 0 {
        return Err(ParseError("--polish-min-depth 必须 ≥1".into()));
    }
    if !(cfg.polish_call_fract > 0.0 && cfg.polish_call_fract <= 1.0) {
        return Err(ParseError("--polish-call-fract 必须在 (0,1]".into()));
    }
    if cfg.polish_reads && (cfg.reference.is_none() || cfg.gff.is_none()) {
        return Err(ParseError(
            "--polish-reads 须配 --ref 与 --gff：polishing 的输入是参考引导生成的 target_pseudo.fa"
                .into(),
        ));
    }
    if cfg.polish_reads && !cfg.species.is_empty() {
        return Err(ParseError(
            "--polish-reads 仅支持单参考 assembly；pan 多画布请逐参考运行".into(),
        ));
    }
    if cfg.pseudo_pad > 1_000_000 {
        return Err(ParseError("--pseudo-pad 不能超过 1,000,000".into()));
    }
    if !(cfg.allele_min_identity > 0.0 && cfg.allele_min_identity <= 1.0) {
        return Err(ParseError("--allele-min-identity 必须在 (0,1]".into()));
    }
    if !(cfg.allele_min_overlap > 0.0 && cfg.allele_min_overlap <= 1.0) {
        return Err(ParseError("--allele-min-overlap 必须在 (0,1]".into()));
    }
    if cfg.allele_min_bp == 0 {
        return Err(ParseError("--allele-min-bp 必须 ≥1".into()));
    }
    if !(cfg.allele_min_complexity >= 0.0 && cfg.allele_min_complexity <= 1.0) {
        return Err(ParseError("--allele-min-complexity 必须在 [0,1]".into()));
    }
    if cfg.allele_max_shift < 0 || cfg.allele_max_shift > 10_000 {
        return Err(ParseError("--allele-max-shift 必须在 [0,10000]".into()));
    }
    if let Some(p) = cfg.coverage_peak {
        if !p.is_finite() || p <= 0.0 {
            return Err(ParseError("--coverage-peak 必须 > 0".into()));
        }
    }
    // dup 分组默认开启：后端 internal|jcvi；`--dup-groups` 是显式覆盖，
    // `--no-dup-groups` 是旧路径逃生口；伴侣旗标只在自动分组时生效。
    if cfg.dup_backend != "internal" && cfg.dup_backend != "jcvi" {
        return Err(ParseError(format!(
            "--dup-backend 取 internal|jcvi: {}",
            cfg.dup_backend
        )));
    }
    if cfg.no_dup_groups && cfg.dup_backend != "internal" {
        return Err(ParseError(
            "--no-dup-groups 与 --dup-backend jcvi 矛盾：关闭自动分组时后端选择无效".into(),
        ));
    }
    if cfg.dup_groups.is_some() && cfg.no_dup_groups {
        return Err(ParseError(
            "--dup-groups 与 --no-dup-groups 矛盾：显式分组文件与关闭自动分组只能二选一".into(),
        ));
    }
    if cfg.dup_groups.is_some()
        && (cfg.dup_backend != "internal" || !cfg.dup_jcvi_python.is_empty())
    {
        return Err(ParseError(
            "--dup-backend/--jcvi-python 只在自动分组时生效：给定 --dup-groups 时请去掉".into(),
        ));
    }
    if !cfg.species.is_empty() && (cfg.dup_backend != "internal" || !cfg.dup_jcvi_python.is_empty())
    {
        return Err(ParseError(
            "--dup-backend/--jcvi-python 是单参考自动分组的选项；pan 的 dup 后端在 panloci 的 --dup-backend 选".into(),
        ));
    }
    if !(cfg.allele_max_cov_frac > 0.0 && cfg.allele_max_cov_frac <= 1.0) {
        return Err(ParseError("--allele-max-cov-frac 必须在 (0,1]".into()));
    }
    if cfg.no_read_cache && cfg.read_cache != CacheChoice::Auto {
        return Err(ParseError(
            "--no-read-cache 与 --read-cache 矛盾：只能二选一".into(),
        ));
    }
    if cfg.left.is_empty() && cfg.single.is_empty() && cfg.contigs.is_none() {
        return Err(ParseError(
            "至少需要 --left、--single 或 --contigs 输入".into(),
        ));
    }
    let has_reads = !cfg.left.is_empty() || !cfg.single.is_empty();
    if cfg.polish_reads && !has_reads {
        return Err(ParseError(
            "--polish-reads 需要 reads（--left/--right 或 --single）".into(),
        ));
    }
    if cfg.contigs.is_some()
        && !has_reads
        && (cfg.fill_gaps_explicit
            || cfg.local_assemble_explicit
            || cfg.ploidy_read_ref
            || cfg.ploidy_read_phase
            || cfg.polish_reads)
    {
        return Err(ParseError(
            "--contigs 模式下 --fill-gaps/--local-assemble/--ploidy-read-*/--polish-reads 需要 reads（--left/--single）"
                .into(),
        ));
    }
    if cfg.contigs.is_some()
        && !(cfg.left.is_empty() && cfg.right.is_empty() && cfg.single.is_empty())
        && !(cfg.fill_gaps_explicit || cfg.local_assemble_explicit || cfg.polish_reads)
    {
        return Err(ParseError(
            "--contigs 不能与 --left/--right/--single 同时使用（--fill-gaps/--local-assemble/--polish-reads 需要 reads 的步骤除外）"
                .into(),
        ));
    }
    if cfg.links.is_some() && cfg.contigs.is_none() {
        return Err(ParseError("--links 仅在 --contigs 模式下使用".into()));
    }
    if !cfg.left.is_empty() && !cfg.right.is_empty() && cfg.left.len() != cfg.right.len() {
        return Err(ParseError(format!(
            "--left/--right 文件数必须一致: {} != {}",
            cfg.left.len(),
            cfg.right.len()
        )));
    }
    if cfg.contigs.is_none() && cfg.left.is_empty() && !cfg.right.is_empty() {
        return Err(ParseError("--right 必须与 --left 配对使用".into()));
    }
    if cfg.contigs.is_none() && !cfg.left.is_empty() && cfg.right.is_empty() {
        return Err(ParseError(
            "PE 输入缺少 --right（如确为单端请用 --single）".into(),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(v: &[&str]) -> Result<Config, ParseError> {
        parse_args(std::iter::once("reseq".to_string()).chain(v.iter().map(|s| s.to_string())))
    }

    #[test]
    fn basic_pe() {
        let c = parse(&[
            "--left",
            "a.fq.gz,b.fq.gz",
            "--right",
            "c.fq.gz,d.fq.gz",
            "-o",
            "out",
        ])
        .unwrap();
        assert_eq!(c.left.len(), 2);
        assert_eq!(c.right.len(), 2);
        assert_eq!(c.output, PathBuf::from("out"));
        assert_eq!(c.k, 25);
    }

    #[test]
    fn fill_anchor_and_indel_paint_flags() {
        let c = parse(&[
            "--left",
            "a.fq",
            "--right",
            "b.fq",
            "--fill-gaps",
            "--indel-aware-paint",
        ])
        .unwrap();
        assert!(c.fill_gaps && c.run_fill_gaps() && c.indel_aware_paint);
        assert!(c.fill_gaps_explicit);
        assert!(!c.fill_self_anchor && !c.fill_ref_bait);
        // 单参考 assembly 默认开补洞；--no-fill-gaps 可关，pan 默认不自动开。
        assert!(parse(&["--left", "a.fq", "--right", "b.fq"]).unwrap().run_fill_gaps());
        assert!(!parse(&["--left", "a.fq", "--right", "b.fq", "--no-fill-gaps"]).unwrap().run_fill_gaps());
        // 单个 --species 会归一化成单参考画布（默认开）；≥2 个才是真 pan 默认关。
        assert!(parse(&["--species", "A=a.fa:a.gff", "r.fq"]).unwrap().run_fill_gaps());
        assert!(parse(&["--left", "a.fq", "--right", "b.fq"]).unwrap().run_local_assemble());
        assert!(!parse(&["--left", "a.fq", "--right", "b.fq", "--no-local-assemble"])
            .unwrap()
            .run_local_assemble());
        let pan = parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "r.fq",
        ])
        .unwrap();
        assert!(!pan.run_fill_gaps() && !pan.run_local_assemble());
        // indel-aware 分段投影默认开启；保留显式回退与兼容 no-op 正开关。
        assert!(parse(&["--left", "a.fq", "--right", "b.fq"]).unwrap().indel_aware_paint);
        assert!(!parse(&[
            "--left",
            "a.fq",
            "--right",
            "b.fq",
            "--no-indel-aware-paint",
        ])
        .unwrap()
        .indel_aware_paint);
        assert!(parse(&[
            "--left",
            "a.fq",
            "--right",
            "b.fq",
            "--no-indel-aware-paint",
            "--indel-aware-paint",
        ])
        .unwrap()
        .indel_aware_paint);
        // 自锚定/参考兜底/分段投影都有明确依赖关系。
        assert!(parse(&["--left", "a.fq", "--right", "b.fq", "--fill-self-anchor"]).is_ok());
        assert!(parse(&[
            "--left",
            "a.fq",
            "--right",
            "b.fq",
            "--no-fill-gaps",
            "--fill-self-anchor",
        ])
        .is_err());
        assert!(parse(&["--left", "a.fq", "--right", "b.fq", "--fill-ref-bait"]).is_err());
        let c = parse(&[
            "--left",
            "a.fq",
            "--right",
            "b.fq",
            "--fill-gaps",
            "--fill-self-anchor",
            "--fill-ref-bait",
        ])
        .unwrap();
        assert!(c.fill_self_anchor && c.fill_ref_bait);
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--fill-gaps",
            "--fill-self-anchor",
            "--phase",
            "r.fq",
        ])
        .is_err());
        // pan 画布 fill 默认关：依赖 fill 的 companion 旗标必须配显式 --fill-gaps。
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "--fill-self-anchor",
            "r.fq",
        ])
        .is_err());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "--fill-gaps",
            "--fill-self-anchor",
            "r.fq",
        ])
        .is_ok());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "--ploidy",
            "4",
            "--ploidy-read-ref",
            "r.fq",
        ])
        .is_err());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "--ploidy",
            "4",
            "--fill-gaps",
            "--ploidy-read-ref",
            "r.fq",
        ])
        .is_ok());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "--ploidy",
            "4",
            "--ploidy-read-phase",
            "r.fq",
        ])
        .is_err());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "--ploidy",
            "4",
            "--local-assemble",
            "--ploidy-read-phase",
            "r.fq",
        ])
        .is_ok());
    }

    #[test]
    fn polish_reads_flags_and_dependencies() {
        let base = parse(&[
            "--left", "a.fq", "--right", "b.fq", "--ref", "r.fa", "--gff", "g.gff",
        ])
        .unwrap();
        assert!(!base.polish_reads);
        assert_eq!(base.polish_aligner, "minibwa");
        assert_eq!(base.minimap2_bin, "minimap2");
        assert_eq!(base.minibwa_bin, "minibwa");
        assert_eq!(base.samtools_bin, "samtools");
        assert_eq!(base.polish_min_mq, 20);
        assert_eq!(base.polish_min_depth, 1);
        assert!((base.polish_call_fract - 0.75).abs() < 1e-12);
        assert_eq!(base.polish_threads, 0);

        let c = parse(&[
            "--left", "a.fq", "--right", "b.fq", "--ref", "r.fa", "--gff", "g.gff",
            "--polish-reads", "--polish-aligner", "minibwa",
            "--minimap2-bin", "/opt/mm2", "--minibwa-bin", "/opt/mb",
            "--samtools-bin", "/opt/st",
            "--polish-min-mq", "30", "--polish-min-depth", "2",
            "--polish-call-fract", "0.6", "--polish-threads", "8",
        ])
        .unwrap();
        assert!(c.polish_reads);
        assert_eq!(c.polish_aligner, "minibwa");
        assert_eq!(c.minimap2_bin, "/opt/mm2");
        assert_eq!(c.minibwa_bin, "/opt/mb");
        assert_eq!(c.samtools_bin, "/opt/st");
        assert_eq!(c.polish_min_mq, 30);
        assert_eq!(c.polish_min_depth, 2);
        assert!((c.polish_call_fract - 0.6).abs() < 1e-12);
        assert_eq!(c.polish_threads, 8);

        // 缺参考/注释、缺 reads、或参数越界均报错。
        assert!(parse(&[
            "--left", "a.fq", "--right", "b.fq", "--ref", "r.fa", "--polish-reads",
        ])
        .is_err());
        assert!(parse(&[
            "--contigs", "c.fa", "--ref", "r.fa", "--gff", "g.gff", "--polish-reads",
        ])
        .is_err());
        assert!(parse(&[
            "--left", "a.fq", "--right", "b.fq", "--ref", "r.fa", "--gff", "g.gff",
            "--polish-reads", "--polish-min-depth", "0",
        ])
        .is_err());
        assert!(parse(&[
            "--left", "a.fq", "--right", "b.fq", "--ref", "r.fa", "--gff", "g.gff",
            "--polish-reads", "--polish-call-fract", "0",
        ])
        .is_err());
        assert!(parse(&[
            "--left", "a.fq", "--right", "b.fq", "--ref", "r.fa", "--gff", "g.gff",
            "--polish-reads", "--polish-aligner", "wfmash",
        ])
        .is_err());
        // 多参考 pan 不是该步骤的目标。
        assert!(parse(&[
            "--species", "A=a.fa:a.gff", "--species", "B=b.fa:b.gff",
            "--pan-loci", "l.tsv", "r.fq", "--polish-reads",
        ])
        .is_err());
        // --contigs + reads 时显式 --polish-reads 被允许。
        assert!(parse(&[
            "--contigs", "c.fa", "--left", "a.fq", "--right", "b.fq",
            "--ref", "r.fa", "--gff", "g.gff", "--polish-reads",
        ])
        .is_ok());
    }

    #[test]
    fn rejects_overflow_size_and_zero_sketch() {
        assert!(parse_size("18446744073709551615G").is_err());
        assert_eq!(parse_size("24G").unwrap(), 24_000_000_000);
        let base = vec![
            "--species".to_string(),
            "A=a.fa:a.gff".to_string(),
            "--species".to_string(),
            "B=b.fa:b.gff".to_string(),
            "--orth".to_string(),
            "orth.tsv".to_string(),
        ];
        let mut zero = base.clone();
        zero.extend(["--dup-sketch".to_string(), "0".to_string()]);
        assert!(parse_panloci_args(zero).is_err());
        let mut eight = base;
        eight.extend(["--dup-sketch".to_string(), "8".to_string()]);
        assert!(parse_panloci_args(eight).is_ok());
    }

    #[test]
    fn rejects_invalid_flag_combinations() {
        assert!(parse(&["--single", "x.fq", "--no-ploidy-ref-allele"]).is_err());
        assert!(parse(&[
            "--single",
            "x.fq",
            "--no-read-cache",
            "--read-cache",
            "disk"
        ])
        .is_err());
        assert!(parse(&["--contigs", "x.fa", "--fill-gaps"]).is_err());
        assert!(parse(&[
            "--single",
            "x.fq",
            "--no-dup-groups",
            "--dup-backend",
            "jcvi"
        ])
        .is_err());
        assert!(parse(&["--left", "a.fq,b.fq", "--right", "c.fq"]).is_err());
    }

    #[test]
    fn rejects_unpaired_pe() {
        assert!(parse(&["--left", "a.fq"]).is_err());
        assert!(parse(&["--right", "b.fq"]).is_err());
        assert!(parse(&["--left", "a.fq", "--right", "b.fq"]).is_ok());
    }

    #[test]
    fn parses_allele_pair_budget() {
        // G6 熔断预算（opt-in）：默认 0 = 不限（旧行为）；显式值都收；负数/非数值拒绝。
        let c = parse(&["--single", "x.fq"]).unwrap();
        assert_eq!(c.allele_pair_budget, 0);
        let c = parse(&["--single", "x.fq", "--allele-pair-budget", "0"]).unwrap();
        assert_eq!(c.allele_pair_budget, 0);
        let c = parse(&["--single", "x.fq", "--allele-pair-budget", "123456"]).unwrap();
        assert_eq!(c.allele_pair_budget, 123_456);
        assert!(parse(&["--single", "x.fq", "--allele-pair-budget", "-1"]).is_err());
        assert!(parse(&["--single", "x.fq", "--allele-pair-budget", "abc"]).is_err());
    }

    #[test]
    fn parses_min_cov_and_size() {
        let c = parse(&["--single", "x.fq", "--min-cov", "5"]).unwrap();
        assert_eq!(c.min_cov, Some(5));
        let c = parse(&["--single", "x.fq", "--min-cov", "auto"]).unwrap();
        assert_eq!(c.min_cov, None);
        assert_eq!(parse_size("24G").unwrap(), 24_000_000_000);
        assert_eq!(parse_size("800M").unwrap(), 800_000_000);
    }

    #[test]
    fn k_bounds() {
        assert!(parse(&["--single", "x.fq", "--k", "31"]).is_ok());
        assert!(parse(&["--single", "x.fq", "--k", "32"]).is_err());
        assert!(parse(&["--single", "x.fq", "--k", "0"]).is_err());
    }

    #[test]
    fn inline_values() {
        let c = parse(&["--single=x.fq", "--k=21"]).unwrap();
        assert_eq!(c.single[0], PathBuf::from("x.fq"));
        assert_eq!(c.k, 21);
    }

    #[test]
    fn contigs_mode_excludes_reads() {
        let c = parse(&["--contigs", "old.contigs.fa", "--links", "p.tsv"]).unwrap();
        assert_eq!(
            c.contigs.as_deref(),
            Some(std::path::Path::new("old.contigs.fa"))
        );
        assert_eq!(c.links.as_deref(), Some(std::path::Path::new("p.tsv")));
        assert!(parse(&["--contigs", "x.fa", "--left", "a.fq"]).is_err());
        assert!(parse(&["--links", "p.tsv"]).is_err());
    }

    fn cli(v: &[&str]) -> Result<Cli, ParseError> {
        parse_cli(std::iter::once("reseq2gene".to_string()).chain(v.iter().map(|s| s.to_string())))
    }

    #[test]
    fn assembly_positional_inputs() {
        let Cli::Assembly(c) = cli(&[
            "assembly", "r.fq.gz", "-o", "out", "--ref", "r.fa", "--gff", "r.gff3",
        ])
        .unwrap() else {
            panic!("expected assembly");
        };
        assert_eq!(c.single, vec![PathBuf::from("r.fq.gz")]);

        let Cli::Assembly(c) = cli(&[
            "assembly", "r1.fq.gz", "r2.fq.gz", "--ref", "r.fa", "--gff", "r.gff3",
        ])
        .unwrap() else {
            panic!("expected assembly");
        };
        assert_eq!(c.left, vec![PathBuf::from("r1.fq.gz")]);
        assert_eq!(c.right, vec![PathBuf::from("r2.fq.gz")]);

        assert!(cli(&["assembly", "a", "b", "c"]).is_err());
        assert!(cli(&["assembly", "a", "--left", "b", "--right", "c"]).is_err());
        // 对外子命令要求参考 + 注释
        assert!(cli(&["assembly", "r.fq.gz"]).is_err());
    }

    #[test]
    fn legacy_assembly_without_subcommand() {
        let Cli::Assembly(c) = cli(&["--single", "x.fq", "--k", "21"]).unwrap() else {
            panic!("expected assembly");
        };
        assert_eq!(c.k, 21);
    }

    #[test]
    fn predict_args() {
        let Cli::Predict(p) = cli(&[
            "predict",
            "run/out",
            "--ref-gff",
            "ref.gff3",
            "--threads",
            "16",
            "--skip-train",
        ])
        .unwrap() else {
            panic!("expected predict");
        };
        assert_eq!(p.assembly, Some(PathBuf::from("run/out")));
        assert_eq!(p.ref_gff, Some(PathBuf::from("ref.gff3")));
        assert_eq!(p.threads, 16);
        assert!(p.skip_train);
        assert_eq!(p.species, "reseq_predict");
    }

    #[test]
    fn predict_requires_ref_gff_and_input() {
        assert!(cli(&["predict", "out"]).is_err());
        assert!(cli(&["predict", "--ref-gff", "ref.gff3"]).is_err());
        assert!(cli(&["predict", "out", "--ref-gff", "ref.gff3"]).is_ok());
        assert!(cli(&["predict", "--pseudo", "p.fa", "--ref-gff", "ref.gff3"]).is_err());
    }

    #[test]
    fn dupscan_backend_flags() {
        let Cli::Dupscan(c) = cli(&[
            "dupscan",
            "--ref",
            "r.fa",
            "--gff",
            "r.gff",
            "--backend",
            "jcvi",
            "--jcvi-nmax=5",
            "--jcvi-evalue",
            "1e-5",
            "--jcvi-keep-work",
        ])
        .unwrap() else {
            panic!("expected dupscan");
        };
        assert_eq!(c.backend, "jcvi");
        assert_eq!(c.jcvi_nmax, 5);
        assert_eq!(c.jcvi_evalue, "1e-5");
        assert!(c.jcvi_keep_work);
        // 默认仍是 internal，不引入外部依赖
        let Cli::Dupscan(c) = cli(&["dupscan", "--ref", "r.fa", "--gff", "r.gff"]).unwrap() else {
            panic!("expected dupscan");
        };
        assert_eq!(c.backend, "internal");
        assert!(cli(&["dupscan", "--ref", "r", "--gff", "g", "--backend", "mcscan"]).is_err());
    }

    #[test]
    fn panorth_species_flags() {
        let Cli::Panorth(c) = cli(&[
            "panorth",
            "--species",
            "A=a.fa:a.gff",
            "--species=b.gfa:b.gff",
            "--rbh-min-id=40",
            "--pan-pairs",
            "3",
            "--pan-keep-work",
            "-o",
            "orth.tsv",
        ])
        .unwrap() else {
            panic!("expected panorth");
        };
        assert_eq!(c.species.len(), 2);
        assert_eq!(c.species[0].name, "A");
        assert_eq!(c.species[0].genome, PathBuf::from("a.fa"));
        assert_eq!(c.species[0].gff, PathBuf::from("a.gff"));
        // 缺名 → 按输入序编号
        assert_eq!(c.species[1].name, "sp2");
        assert_eq!(c.min_id, 40.0);
        assert_eq!(c.parallel_pairs, 3);
        assert!(c.keep_work);
        assert_eq!(c.output, PathBuf::from("orth.tsv"));
        // 少于 2 物种 / 名字重复 / 段数错误 / 阈值出界 都要报错
        assert!(cli(&["panorth", "--species", "a.fa:a.gff"]).is_err());
        assert!(cli(&[
            "panorth",
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "A=b.fa:b.gff"
        ])
        .is_err());
        assert!(cli(&[
            "panorth",
            "--species",
            "/p/with:colon:x:gfa:x:gff",
            "--species",
            "b.fa:b.gff"
        ])
        .is_err());
        assert!(cli(&[
            "panorth",
            "--species",
            "a:a",
            "--species",
            "b:b",
            "--rbh-min-id",
            "120"
        ])
        .is_err());
    }

    #[test]
    fn assembly_species_sugar_and_multiref() {
        // 单物种 = --ref/--gff sugar（默认路径零改动）
        let c = parse(&["--species", "A=a.fa:a.gff", "r.fq"]).unwrap();
        assert_eq!(c.reference, Some(PathBuf::from("a.fa")));
        assert_eq!(c.gff, Some(PathBuf::from("a.gff")));
        assert!(c.species.is_empty());
        // 多物种必须 --pan-loci
        let e = parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "r.fq",
        ])
        .unwrap_err();
        assert!(e.to_string().contains("--pan-loci"), "{e}");
        let c = parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
            "r.fq",
        ])
        .unwrap();
        assert_eq!(c.species.len(), 2);
        assert_eq!(c.species[1].name, "sp2");
        assert_eq!(c.pan_loci, Some(PathBuf::from("l.tsv")));
        // 混用/缺省/重复/非法名都被拒
        assert!(parse(&["--species", "A=a.fa:a.gff", "--ref", "x.fa", "r.fq"]).is_err());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l",
            "--dup-groups",
            "d",
            "r.fq"
        ])
        .is_err());
        assert!(parse(&["--pan-loci", "l.tsv", "r.fq"]).is_err());
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "A=c.fa:c.gff",
            "--pan-loci",
            "l",
            "r.fq"
        ])
        .is_err());
        assert!(parse(&["--species", "bad/n=a.fa:a.gff", "--pan-loci", "l", "r.fq"]).is_err());
    }

    #[test]
    fn assembly_dup_default_and_backend() {
        let base = ["--ref", "r.fa", "--gff", "r.gff"];
        // 默认：自动分组、internal、无逃生口
        let c = parse(&[&base[..], &["reads.fq"][..]].concat()).unwrap();
        assert_eq!(c.dup_backend, "internal");
        assert!(c.dup_jcvi_python.is_empty());
        assert!(!c.no_dup_groups);
        assert!(c.dup_groups.is_none());
        // 后端选择
        let c = parse(
            &[
                &base[..],
                &[
                    "--dup-backend",
                    "jcvi",
                    "--jcvi-python",
                    "/x/py",
                    "reads.fq",
                ][..],
            ]
            .concat(),
        )
        .unwrap();
        assert_eq!(c.dup_backend, "jcvi");
        assert_eq!(c.dup_jcvi_python, "/x/py");
        assert!(
            parse(&[&base[..], &["--dup-backend", "mcscan", "reads.fq"][..]].concat()).is_err()
        );
        // 覆盖/退出互斥；显式文件下伴侣旗标报错
        assert!(parse(
            &[
                &base[..],
                &["--dup-groups", "d.tsv", "--no-dup-groups", "reads.fq"][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &base[..],
                &["--dup-groups", "d.tsv", "--dup-backend", "jcvi", "reads.fq"][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--dup-groups",
                    "d.tsv",
                    "--jcvi-python",
                    "/x/py",
                    "reads.fq"
                ][..]
            ]
            .concat()
        )
        .is_err());
        // pan 的后端在 panloci：多物种下拒绝 assembly 后端旗标；--no-dup-groups 允许
        let two = [
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
        ];
        assert!(parse(&[&two[..], &["--dup-backend", "jcvi", "reads.fq"][..]].concat()).is_err());
        let c = parse(&[&two[..], &["--no-dup-groups", "reads.fq"][..]].concat()).unwrap();
        assert!(c.no_dup_groups);
        // 单物种 sugar 下 --dup-backend 可用（归一化为单参考）
        let c = parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--dup-backend",
            "jcvi",
            "reads.fq",
        ])
        .unwrap();
        assert_eq!(c.dup_backend, "jcvi");
    }

    #[test]
    fn assembly_phase_rules() {
        let two = [
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
        ];
        // 基本开关 + 默认 margin
        let c = parse(&[&two[..], &["--phase", "r.fq"]].concat()).unwrap();
        assert!(c.phase);
        assert_eq!(c.phase_margin, 2.0);
        assert!(c.phase_lineages.is_empty());
        let c = parse(&[&two[..], &["--phase", "--phase-margin", "4.5", "r.fq"]].concat()).unwrap();
        assert_eq!(c.phase_margin, 4.5);
        // 系谱标注形状与成员合法性
        let c = parse(
            &[
                &two[..],
                &[
                    "--phase",
                    "--phase-lineages",
                    "P=A,B",
                    "--phase-lineages",
                    "W=B,A",
                    "r.fq",
                ][..],
            ]
            .concat(),
        )
        .unwrap();
        assert_eq!(c.phase_lineages.len(), 2);
        assert_eq!(
            c.phase_lineages[0].1,
            vec!["A".to_string(), "B".to_string()]
        );
        // 同系重复成员 / 未声明物种 / 系名重复 → 拒
        assert!(parse(
            &[
                &two[..],
                &["--phase", "--phase-lineages", "P=A,A", "r.fq"][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &two[..],
                &["--phase", "--phase-lineages", "P=A,X", "r.fq"][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &two[..],
                &[
                    "--phase",
                    "--phase-lineages",
                    "P=A",
                    "--phase-lineages",
                    "P=B",
                    "r.fq"
                ][..]
            ]
            .concat()
        )
        .is_err());
        // 无 --phase 的伴生参数、单物种、无物种、越界 margin → 拒
        assert!(parse(&[&two[..], &["--phase-margin", "3", "r.fq"]].concat()).is_err());
        assert!(parse(&[&two[..], &["--phase-lineages", "P=A", "r.fq"]].concat()).is_err());
        assert!(parse(&["--species", "A=a.fa:a.gff", "--phase", "r.fq"]).is_err());
        assert!(parse(&["--ref", "r.fa", "--gff", "r.gff", "--phase", "r.fq"]).is_err());
        assert!(
            parse(&[&two[..], &["--phase", "--phase-margin", "0.5", "r.fq"]].concat()).is_err()
        );
        assert!(
            parse(&[&two[..], &["--phase", "--phase-margin", "101", "r.fq"]].concat()).is_err()
        );
    }

    #[test]
    fn assembly_pan_graph_assist_rules() {
        let two = [
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
        ];
        // 默认：关闭、min_len=60（现行为零改动）
        let c = parse(&[&two[..], &["r.fq"]].concat()).unwrap();
        assert!(!c.pan_graph_assist && c.pan_graph_assist_min_len == 60);
        // 开启 + 伴参
        let c = parse(
            &[
                &two[..],
                &[
                    "--pan-graph-assist",
                    "--pan-graph-assist-min-len",
                    "80",
                    "r.fq",
                ],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.pan_graph_assist && c.pan_graph_assist_min_len == 80);
        // 伴参无主旗标 → 拒（仓惯例）
        assert!(
            parse(&[&two[..], &["--pan-graph-assist-min-len", "80", "r.fq"]].concat()).is_err()
        );
        // min-len 非整数 / 0 → 拒
        assert!(parse(
            &[
                &two[..],
                &[
                    "--pan-graph-assist",
                    "--pan-graph-assist-min-len",
                    "x",
                    "r.fq"
                ]
            ]
            .concat()
        )
        .is_err());
        let e = parse(
            &[
                &two[..],
                &[
                    "--pan-graph-assist",
                    "--pan-graph-assist-min-len",
                    "0",
                    "r.fq",
                ],
            ]
            .concat(),
        )
        .err()
        .unwrap()
        .to_string();
        assert!(e.contains("≥1"), "{e}");
        // 单画布（sugar 路径）开主旗标 → 拒
        assert!(
            parse(["--species", "A=a.fa:a.gff", "--pan-graph-assist", "r.fq"].as_slice()).is_err()
        );
        // 无 --species 直接开 → 拒
        assert!(parse(["--pan-graph-assist", "r.fq"].as_slice()).is_err());
        // 与 prune / phase / ploidy 互斥
        let e = parse(
            &[
                &two[..],
                &[
                    "--pan-orth",
                    "o.tsv",
                    "--pan-prune",
                    "--pan-graph-assist",
                    "r.fq",
                ],
            ]
            .concat(),
        )
        .err()
        .unwrap()
        .to_string();
        assert!(e.contains("--pan-prune/--phase/--ploidy"), "{e}");
        assert!(parse(&[&two[..], &["--phase", "--pan-graph-assist", "r.fq"]].concat()).is_err());
        assert!(
            parse(&[&two[..], &["--ploidy", "2", "--pan-graph-assist", "r.fq"]].concat()).is_err()
        );
    }

    #[test]
    fn assembly_pan_prune_rules() {
        let two = [
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "l.tsv",
        ];
        let po = ["--pan-orth", "orth.tsv"];
        // 默认：裁剪关、τ=0.95、无 orth/anchor（现行为零改动）
        let c = parse(&[&two[..], &["--phase", "r.fq"]].concat()).unwrap();
        assert!(!c.pan_prune && (c.pan_prune_pident - 0.95).abs() < f64::EPSILON);
        assert!(c.pan_orth.is_none() && c.pan_anchor.is_none());
        // 开启 = --pan-prune + --pan-orth；锚默认 None（驱动侧取声明序第一个）
        let c = parse(&[&two[..], &po[..], &["--pan-prune", "r.fq"]].concat()).unwrap();
        assert!(c.pan_prune && c.pan_anchor.is_none());
        // 伴侣参数无主旗标 → 拒（仓惯例：显式非默认值须配主旗标）
        assert!(parse(&[&two[..], &po[..], &["r.fq"]].concat()).is_err());
        assert!(parse(
            &[
                &two[..],
                &po[..],
                &["--pan-prune-pident", "0.9", "--pan-prune", "r.fq"]
            ]
            .concat()
        )
        .is_ok());
        assert!(parse(&[&two[..], &["--pan-prune-pident", "0.9", "r.fq"]].concat()).is_err());
        assert!(parse(&[&two[..], &["--pan-anchor", "A", "r.fq"]].concat()).is_ok());
        assert!(parse(&[&two[..], &["--pan-anchor", "X", "r.fq"]].concat()).is_err());
        // --pan-prune 缺身份源 / 锚物种未声明 / τ 越界 → 拒
        let e = parse(&[&two[..], &["--pan-prune", "r.fq"]].concat())
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains("--pan-orth"), "{e}");
        let e = parse(
            &[
                &two[..],
                &po[..],
                &["--pan-prune", "--pan-anchor", "X", "r.fq"],
            ]
            .concat(),
        )
        .err()
        .unwrap()
        .to_string();
        assert!(e.contains("--pan-anchor"), "{e}");
        assert!(parse(
            &[
                &two[..],
                &po[..],
                &["--pan-prune", "--pan-prune-pident", "1.5", "r.fq"]
            ]
            .concat()
        )
        .is_err());
        // 与分类层机制互斥（假 0ofN / 假剂量防线）
        let e = parse(&[&two[..], &po[..], &["--pan-prune", "--phase", "r.fq"]].concat())
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains("互斥"), "{e}");
        assert!(
            parse(&[&two[..], &po[..], &["--pan-prune", "--ploidy", "4", "r.fq"]].concat())
                .is_err()
        );
        // 单物种 / 无物种 → 拒
        assert!(parse(&[
            "--species",
            "A=a.fa:a.gff",
            "--pan-orth",
            "o.tsv",
            "--pan-prune",
            "r.fq"
        ])
        .is_err());
        assert!(parse(&["--pan-orth", "o.tsv", "--pan-prune", "r.fq"]).is_err());
    }

    #[test]
    fn assembly_spliced_rules() {
        let base = ["--ref", "r.fa", "--gff", "r.gff"];
        // G3 起默认开启（通道活性 = !no_spliced ∧ 有标注，由 main 组合）
        let c = parse(&[&base[..], &["reads.fq"]].concat()).unwrap();
        assert!(!c.no_spliced && !c.spliced);
        assert_eq!(c.miniprot_bin, "miniprot");
        assert_eq!(c.spliced_min_contig, 300);
        // 兼容臂 + 覆写照常接受
        let c = parse(
            &[
                &base[..],
                &[
                    "--spliced",
                    "--miniprot-bin",
                    "/opt/bin/miniprot",
                    "--spliced-min-block",
                    "48",
                    "reads.fq",
                ][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.spliced && !c.no_spliced);
        assert_eq!(c.miniprot_bin, "/opt/bin/miniprot");
        assert_eq!(c.spliced_min_block, 48);
        // 逃生口
        let c = parse(&[&base[..], &["--no-spliced", "reads.fq"]].concat()).unwrap();
        assert!(c.no_spliced);
        // 矛盾旗标
        assert!(
            parse(&[&base[..], &["--spliced", "--no-spliced", "reads.fq"][..]].concat()).is_err()
        );
        // 通道不活跃（被关闭）时伴随参数无效
        assert!(parse(
            &[
                &base[..],
                &["--no-spliced", "--spliced-min-block", "48", "reads.fq"][..]
            ]
            .concat()
        )
        .is_err());
        // 无标注来源时显式 --spliced 拒（显式意图落空必须炸）…
        assert!(parse(&["--spliced", "r.fq"]).is_err());
        assert!(parse(&["--ref", "r.fa", "--spliced", "r.fq"]).is_err());
        // …de novo 默认轨则整体无通道、零参也零报错（--ref 必须配 --gff 是既有
        // 成对规则，de novo = 不带 ref）
        let c = parse(&["r.fq"]).unwrap();
        assert!(!c.no_spliced && !c.spliced);
        assert!(parse(&["--spliced-min-block", "48", "r.fq"]).is_err());
        // 范围（默认开下无条件）
        assert!(
            parse(&[&base[..], &["--spliced-min-block", "3", "reads.fq"][..]].concat()).is_err()
        );
        assert!(
            parse(&[&base[..], &["--spliced-max-intron", "999", "reads.fq"][..]].concat()).is_err()
        );
    }

    #[test]
    fn assembly_ploidy_rules() {
        let base = ["--ref", "r.fa", "--gff", "r.gff"];
        // 默认关闭 + 默认剂量
        let c = parse(&[&base[..], &["reads.fq"]].concat()).unwrap();
        assert_eq!(c.ploidy, 0);
        assert!((c.ploidy_min_dosage - 0.6).abs() < f64::EPSILON);
        // 开关 + 剂量覆写
        let c = parse(&[&base[..], &["--ploidy", "4", "reads.fq"]].concat()).unwrap();
        assert_eq!(c.ploidy, 4);
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "6", "--ploidy-min-dosage", "0.3", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!((c.ploidy_min_dosage - 0.3).abs() < f64::EPSILON);
        // 倍性范围 [3,16]；二倍体即默认管线，不开此门
        for bad in ["2", "17", "x", "-1"] {
            assert!(parse(&[&base[..], &["--ploidy", bad, "reads.fq"][..]].concat()).is_err());
        }
        // 剂量范围 [0.1,0.9]
        for bad in ["0.0", "1.0"] {
            assert!(parse(
                &[
                    &base[..],
                    &["--ploidy", "4", "--ploidy-min-dosage", bad, "reads.fq"][..]
                ]
                .concat()
            )
            .is_err());
        }
        // 配套选项必须挂靠 --ploidy
        assert!(
            parse(&[&base[..], &["--ploidy-min-dosage", "0.3", "reads.fq"][..]].concat()).is_err()
        );
        // 无参考形态（既无 --ref/--gff 也非 --species）→ 拒
        assert!(parse(&["--ploidy", "4", "r.fq"]).is_err());
        // 与 --phase 互斥（两种正交机制各管各的）
        assert!(parse(&[&base[..], &["--ploidy", "4", "--phase", "r.fq"][..]].concat()).is_err());
        // 代表视图已默认开启；全量等位序列 opt-in（--ploidy-all）；基因级默认；旧区域级 opt-in
        assert!(!c.ploidy_all);
        assert!(!c.ploidy_genes);
        assert!(!c.ploidy_regions);
        let c = parse(&[&base[..], &["--ploidy", "4", "reads.fq"][..]].concat()).unwrap();
        assert!(!c.ploidy_all);
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-all", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_all);
        assert!(parse(&[&base[..], &["--ploidy-all", "reads.fq"][..]].concat()).is_err());
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-genes", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_genes && !c.ploidy_regions);
        assert!(parse(&[&base[..], &["--ploidy-genes", "reads.fq"][..]].concat()).is_err());
        // 旧区域级逃生口
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-regions", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_regions && !c.ploidy_genes);
        assert!(parse(&[&base[..], &["--ploidy-regions", "reads.fq"][..]].concat()).is_err());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--ploidy-genes",
                    "--ploidy-regions",
                    "reads.fq"
                ][..]
            ]
            .concat()
        )
        .is_err());
        // 参考同源池考据已默认；显式兼容旗标仍须配 --ploidy、配了置位；opt-out 可关闭
        assert!(!c.ploidy_ref_allele && !c.no_ploidy_ref_allele);
        assert!(!c.ploidy_read_ref && !c.ploidy_read_phase && !c.ploidy_pan);
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-ref-allele", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_ref_allele);
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "4", "--no-ploidy-ref-allele", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.no_ploidy_ref_allele && !c.ploidy_ref_allele);
        assert!(parse(&[&base[..], &["--ploidy-ref-allele", "reads.fq"][..]].concat()).is_err());
        // read-backed fallback：须配 --ploidy + --fill-gaps，仅基因级
        let c = parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--fill-gaps",
                    "--ploidy-read-ref",
                    "reads.fq",
                ][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_read_ref);
        // --fill-gaps 默认开启时 --ploidy-read-ref 可直接用；显式 --no-fill-gaps 才报错。
        assert!(parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-read-ref", "reads.fq"][..],
            ]
            .concat()
        )
        .is_ok());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--no-fill-gaps",
                    "--ploidy-read-ref",
                    "reads.fq",
                ][..],
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--fill-gaps",
                    "--ploidy-regions",
                    "--ploidy-read-ref",
                    "reads.fq",
                ][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--fill-gaps",
                    "--no-ploidy-ref-allele",
                    "--ploidy-read-ref",
                    "reads.fq",
                ][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--ploidy-ref-allele",
                    "--no-ploidy-ref-allele",
                    "reads.fq"
                ][..]
            ]
            .concat()
        )
        .is_err());
        // 兼容旗标 --ploidy-top2：仍须配 --ploidy；配了只是 no-op（解析置位）
        let c = parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-top2", "reads.fq"][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_top2);
        assert!(parse(&[&base[..], &["--ploidy-top2", "reads.fq"][..]].concat()).is_err());
    }

    #[test]
    fn ploidy_read_phase_flag_requires_local_assembly() {
        let base = ["assembly", "--ref", "r.fa", "--gff", "g.gff"];
        let c = parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--local-assemble",
                    "--ploidy-read-phase",
                    "reads.fq",
                ][..],
            ]
            .concat(),
        )
        .unwrap();
        assert!(c.ploidy_read_phase);
        // local-assemble 默认开启，可直接启用 read-backed 分相。
        assert!(parse(
            &[
                &base[..],
                &["--ploidy", "4", "--ploidy-read-phase", "reads.fq"][..]
            ]
            .concat()
        )
        .is_ok());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--no-local-assemble",
                    "--ploidy-read-phase",
                    "reads.fq",
                ][..]
            ]
            .concat()
        )
        .is_err());
        assert!(parse(&[&base[..], &["--ploidy-read-phase", "reads.fq"][..]].concat()).is_err());
        assert!(parse(
            &[
                &base[..],
                &[
                    "--ploidy",
                    "4",
                    "--local-assemble",
                    "--ploidy-regions",
                    "--ploidy-read-phase",
                    "reads.fq",
                ][..]
            ]
            .concat()
        )
        .is_err());
    }

    #[test]
    fn ploidy_pan_flag_requires_multi_canvas_pan() {
        let two = [
            "assembly",
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--pan-loci",
            "loci.tsv",
        ];
        let c =
            parse(&[&two[..], &["--ploidy", "4", "--ploidy-pan", "r.fq"][..]].concat()).unwrap();
        assert!(c.ploidy_pan);
        assert!(parse(&[&two[..], &["--ploidy-pan", "r.fq"][..]].concat()).is_err());
        assert!(parse(
            &[
                &two[..],
                &["--ploidy", "4", "--ploidy-pan", "--ploidy-regions", "r.fq"][..]
            ]
            .concat()
        )
        .is_err());
        // 单参考/单画布不允许
        let one = ["assembly", "--ref", "r.fa", "--gff", "r.gff"];
        assert!(
            parse(&[&one[..], &["--ploidy", "4", "--ploidy-pan", "r.fq"][..]].concat()).is_err()
        );
        assert!(parse(
            &[
                &two[..],
                &["--ploidy", "4", "--ploidy-pan", "--ploidy-read-ref", "r.fq"][..]
            ]
            .concat()
        )
        .is_err());
    }

    #[test]
    fn panloci_flags_reuse_dup_family() {
        let Cli::Panloci(c) = cli(&[
            "panloci",
            "--species",
            "A=a.fa:a.gff",
            "--species",
            "B=b.fa:b.gff",
            "--orth",
            "orth.tsv",
            "-o",
            "loci.tsv",
            "--dup-backend",
            "jcvi",
            "--dup-k=21",
            "--jcvi-nmax",
            "6",
        ])
        .unwrap() else {
            panic!("expected panloci");
        };
        assert_eq!(c.species.len(), 2);
        assert_eq!(c.orth, PathBuf::from("orth.tsv"));
        assert_eq!(c.output, PathBuf::from("loci.tsv"));
        assert_eq!(c.backend, "jcvi");
        assert_eq!(c.k, 21);
        assert_eq!(c.jcvi_nmax, 6);
        assert!(cli(&["panloci", "--species", "a:a", "--species", "b:b"]).is_err()); // 缺 --orth
        assert!(cli(&["panloci", "--species", "a:a", "--orth", "o"]).is_err()); // 物种不足
    }
}

//! reseq2gene 命令行入口：assembly（组装 + 基因区提取）/ predict（Augustus 预测）。

mod args;
mod predict;

use std::error::Error;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

use reseq_common::io_util::open_maybe_gz;
use reseq_common::timer::vm_field_kb;
use reseq_graph::builder::{build_unitigs, SolidView};
use reseq_graph::cleanup::{cleanup, cleanup_with_ledger, CleanupParams, Graveyard};
use reseq_graph::output;
use reseq_graph::polish;
use reseq_graph::protein;
use reseq_graph::scaffold::{
    scaffold_contigs, scaffold_from_pair_source, ScaffoldLink, ScaffoldParams, ScaffoldStats,
};
use reseq_graph::spliced;
use reseq_graph::stats;
use reseq_graph::target::{self, TargetParams};
use reseq_graph::types::Unitig;
use reseq_kmer::counter::{
    count_inputs, count_pairs_cached, CountConfig, ReadCache, ReadCacheMode, ShardedCounter,
};
use reseq_kmer::hist;
use reseq_kmer::SeqType;

use crate::args::{parse_cli, CacheChoice, Cli, Config, CountBackend};

/// 高并发小分配（计数 worker、18M unitig）下比 glibc malloc 省碎片少锁竞争。
/// `--no-default-features` 可退回系统分配器（无 C 工具链环境）。
#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    if let Err(e) = run() {
        eprintln!("reseq2gene: error: {e}");
        std::process::exit(1);
    }
}

fn mem_report() -> String {
    let hwm = vm_field_kb("VmHWM:").map(|kb| kb as f64 / 1024.0 / 1024.0);
    let rss = vm_field_kb("VmRSS:").map(|kb| kb as f64 / 1024.0 / 1024.0);
    match (hwm, rss) {
        (Some(h), Some(r)) => format!("HWM {h:.2} GB, RSS {r:.2} GB"),
        (Some(h), None) => format!("HWM {h:.2} GB"),
        _ => "n/a".to_string(),
    }
}

fn log_stage(t: &mut Instant, name: &str) {
    eprintln!(
        "[reseq2gene] {name}: {:.2}s  ({})",
        t.elapsed().as_secs_f64(),
        mem_report()
    );
    *t = Instant::now();
}

fn parse_contig_header(h: &[u8]) -> (f64, u16) {
    let mut cov_mean = 0.0f64;
    let mut cov_min = 0u16;
    for tok in h.split(|b| b.is_ascii_whitespace()) {
        if tok.is_empty() {
            continue;
        }
        if let Some(v) = tok.strip_prefix(b"cov=") {
            cov_mean = std::str::from_utf8(v)
                .ok()
                .and_then(|s| s.parse().ok())
                .unwrap_or(0.0);
        } else if let Some(v) = tok.strip_prefix(b"min_cov=") {
            cov_min = std::str::from_utf8(v)
                .ok()
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
        }
    }
    (cov_mean, cov_min)
}

#[inline]
fn push_loaded_unitig(out: &mut Vec<Unitig>, seq: Vec<u8>, cov_mean: f64, cov_min: u16, k: usize) {
    let n_kmers = if seq.len() >= k { seq.len() - k + 1 } else { 0 };
    out.push(Unitig {
        seq,
        cov_min,
        cov_mean,
        cov_max: 0,
        n_kmers,
        lonely_left: false,
        lonely_right: false,
        bucket: 0,
    });
}

/// 载入已有 contigs.fa：记录顺序必须与 target_placements 中的 NODE 序号一致
/// （即组装时 sort_by_length_desc 后写出的顺序），因此这里不再重新排序。
/// 与 `FastaReader` 逐字节同语义（header 首个空白前 token 无关；序列去 ASCII
/// 空白转大写；记录前空白行跳过；非 '>' 开头报错），但复用行缓冲 + 1MB IO
/// 缓冲，避免 62M 级 contig 每行 String/header 分配。
fn load_contigs(path: &Path, k: usize) -> Result<Vec<Unitig>, Box<dyn Error>> {
    let raw = open_maybe_gz(path)?;
    let mut r = BufReader::with_capacity(1 << 20, raw);
    let mut out: Vec<Unitig> = Vec::new();
    let mut line: Vec<u8> = Vec::with_capacity(256);
    let mut seq: Vec<u8> = Vec::new();
    let mut cur: Option<(f64, u16)> = None;
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n') | Some(b'\r')) {
            line.pop();
        }
        if cur.is_none() {
            if line.iter().all(|b| b.is_ascii_whitespace()) {
                continue;
            }
            if line.first() != Some(&b'>') {
                return Err(reseq_common::error::CommonError::FastaFormat(format!(
                    "记录未以 '>' 开始: {}",
                    String::from_utf8_lossy(&line)
                ))
                .into());
            }
            cur = Some(parse_contig_header(&line[1..]));
            seq = Vec::new();
            continue;
        }
        if line.first() == Some(&b'>') {
            let (cov_mean, cov_min) = cur.take().unwrap();
            push_loaded_unitig(&mut out, std::mem::take(&mut seq), cov_mean, cov_min, k);
            cur = Some(parse_contig_header(&line[1..]));
            continue;
        }
        for &b in &line {
            if !b.is_ascii_whitespace() {
                seq.push(b.to_ascii_uppercase());
            }
        }
    }
    if let Some((cov_mean, cov_min)) = cur {
        push_loaded_unitig(&mut out, seq, cov_mean, cov_min, k);
    }
    Ok(out)
}

/// 从 scaffold_placements.tsv 重建相邻片段间的 PE 链接（support 未持久化，填 0）。
/// 大表（真批 62M 行 / 2.5GB）用复用字节行缓冲 + 直接字段切片解析，避免每行
/// 一次 String 分配与 `Vec<&str>` 收集；校验语义与报错行号保持不变。
fn read_scaffold_links(path: &Path) -> Result<Vec<ScaffoldLink>, Box<dyn Error>> {
    let mut r = BufReader::with_capacity(1 << 20, File::open(path)?);
    let mut line: Vec<u8> = Vec::with_capacity(256);
    let mut out = Vec::new();
    let mut prev: Option<(usize, bool)> = None;
    let mut cur_scaf: Option<String> = None;
    let mut lineno = 0usize;
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        lineno += 1;
        while line
            .last()
            .is_some_and(|b| b.is_ascii_whitespace())
        {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        let t = std::str::from_utf8(&line)
            .map_err(|_| format!("links 第{}行非 UTF-8", lineno))?;
        let mut it = t.split('\t');
        let f0 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        let _f1 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        let f2 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        let _f3 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        let _f4 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        let f5 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        let f6 = it
            .next()
            .ok_or_else(|| format!("links 第{}行字段不足 7 列", lineno))?;
        if f0 == "scaffold" {
            continue;
        }
        let contig: usize = f2
            .strip_prefix("NODE_")
            .ok_or_else(|| format!("links 第{}行 contig 名不是 NODE_*", lineno))?
            .parse()
            .map_err(|_| format!("links 第{}行 NODE id 非整数", lineno))?;
        if contig == 0 {
            return Err(format!("links 第{}行 NODE_0 无效", lineno).into());
        }
        let c = contig - 1;
        let flip = match f5 {
            "+" => false,
            "-" => true,
            other => return Err(format!("links 第{}行 strand 非 +/-: {}", lineno, other).into()),
        };
        let gap: i64 = f6
            .parse()
            .map_err(|_| format!("links 第{}行 gap 非整数: {}", lineno, f6))?;
        let new_scaf = cur_scaf.as_deref() != Some(f0);
        if new_scaf {
            prev = Some((c, flip));
            cur_scaf = Some(f0.to_string());
            continue;
        }
        if let Some((pc, pf)) = prev.replace((c, flip)) {
            out.push(ScaffoldLink {
                c1: pc,
                flip1: pf,
                c2: c,
                flip2: flip,
                gap,
                support: 0,
            });
        }
    }
    Ok(out)
}

/// 从 `X.contigs.fa` 同目录的 `X.assembly_stats.json` 读取覆盖峰 λ。
fn read_coverage_peak(contigs: &Path) -> Option<f64> {
    let s = contigs.to_string_lossy();
    let base = s.strip_suffix(".contigs.fa")?;
    let text = std::fs::read_to_string(format!("{base}.assembly_stats.json")).ok()?;
    for line in text.lines() {
        if let Some(v) = line.trim().strip_prefix("\"coverage_peak\":") {
            return v.trim().trim_end_matches(',').parse().ok();
        }
    }
    None
}

/// 计数 → unitig → 清理 → scaffolding 的结果（或 --contigs 直接载入的结果）。
struct Assembly {
    unitigs: Vec<Unitig>,
    hs: Option<hist::HistStats>,
    min_cov: u16,
    coverage_peak: f64,
    scaf_stats: Option<ScaffoldStats>,
    scaf_lens: Vec<u64>,
    scaf_links: Vec<ScaffoldLink>,
    /// PE FASTQ 在计数阶段已解码的 reads；保留给 scaffolding 与 P0/P1 复用。
    reads: Option<ReadCache>,
    /// `--pan-graph-assist` 坟场账本（cleanup 败者；其余路径恒 None）。
    graveyard: Option<Graveyard>,
}

/// 产物路径：OUT 若为目录（存在为目录或以 '/' 结尾）→ 目录内固定名；否则作为前缀。
struct Artifacts {
    fasta: PathBuf,
    json: PathBuf,
    gfa: PathBuf,
    hist: PathBuf,
    scaffolds: PathBuf,
    placements: PathBuf,
    target_regions: PathBuf,
    target_genes: PathBuf,
    target_placements: PathBuf,
    target_summary: PathBuf,
    target_pseudo: PathBuf,
    target_pseudo_gff: PathBuf,
    target_predict: PathBuf,
    target_purged: PathBuf,
    target_alleles: PathBuf,
    target_het: PathBuf,
    target_pseudo_alt: PathBuf,
    target_pseudo_alt_gff: PathBuf,
    target_novel: PathBuf,
    target_novel_gff: PathBuf,
    target_novel_alt: PathBuf,
    target_novel_alt_gff: PathBuf,
    target_novel_alleles: PathBuf,
    target_gene_manifest: PathBuf,
}

/// 统一 `-o`.contract：已有目录或以 `/` 结尾 ⇒ 目录内固定名前缀 `reseq`；
/// 所有后续产物都必须基于 এই规范化后的 output，避免目录外 sibling/隐藏文件。
fn normalize_output(output: &mut PathBuf) -> std::io::Result<()> {
    let is_dir = output.is_dir() || output.to_string_lossy().ends_with('/');
    if is_dir {
        std::fs::create_dir_all(&output)?;
        *output = output.join("reseq");
    } else if let Some(parent) = output.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn artifact_paths(output: &Path) -> std::io::Result<Artifacts> {
    let is_dir = output.is_dir() || output.to_string_lossy().ends_with('/');
    if is_dir {
        std::fs::create_dir_all(output)?;
        let base = output.join("reseq");
        Ok(Artifacts {
            fasta: base.with_extension("contigs.fa"),
            json: base.with_extension("assembly_stats.json"),
            gfa: base.with_extension("gfa"),
            hist: base.with_extension("kmer_hist.tsv"),
            scaffolds: base.with_extension("scaffolds.fa"),
            placements: base.with_extension("scaffold_placements.tsv"),
            target_regions: PathBuf::from(format!("{}.target_regions.fa", base.display())),
            target_genes: PathBuf::from(format!("{}.target_genes.fa", base.display())),
            target_placements: PathBuf::from(format!("{}.target_placements.tsv", base.display())),
            target_summary: PathBuf::from(format!("{}.target_summary.json", base.display())),
            target_pseudo: PathBuf::from(format!("{}.target_pseudo.fa", base.display())),
            target_pseudo_gff: PathBuf::from(format!("{}.target_pseudo.gff3", base.display())),
            target_predict: PathBuf::from(format!("{}.target_predict.fa", base.display())),
            target_purged: PathBuf::from(format!("{}.target_purged.fa", base.display())),
            target_alleles: PathBuf::from(format!("{}.target_alleles.tsv", base.display())),
            target_het: PathBuf::from(format!("{}.target_het.tsv", base.display())),
            target_pseudo_alt: PathBuf::from(format!("{}.target_pseudo_alt.fa", base.display())),
            target_pseudo_alt_gff: PathBuf::from(format!(
                "{}.target_pseudo_alt.gff3",
                base.display()
            )),
            target_novel: PathBuf::from(format!("{}.target_novel.fa", base.display())),
            target_novel_gff: PathBuf::from(format!("{}.target_novel.gff3", base.display())),
            target_novel_alt: PathBuf::from(format!("{}.target_novel_alt.fa", base.display())),
            target_novel_alt_gff: PathBuf::from(format!(
                "{}.target_novel_alt.gff3",
                base.display()
            )),
            target_novel_alleles: PathBuf::from(format!(
                "{}.target_novel_alleles.tsv",
                base.display()
            )),
            target_gene_manifest: PathBuf::from(format!(
                "{}.target_gene_manifest.tsv",
                base.display()
            )),
        })
    } else {
        if let Some(parent) = output.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let s = output.to_string_lossy();
        Ok(Artifacts {
            fasta: PathBuf::from(format!("{s}.contigs.fa")),
            json: PathBuf::from(format!("{s}.assembly_stats.json")),
            gfa: PathBuf::from(format!("{s}.gfa")),
            hist: PathBuf::from(format!("{s}.kmer_hist.tsv")),
            scaffolds: PathBuf::from(format!("{s}.scaffolds.fa")),
            placements: PathBuf::from(format!("{s}.scaffold_placements.tsv")),
            target_regions: PathBuf::from(format!("{s}.target_regions.fa")),
            target_genes: PathBuf::from(format!("{s}.target_genes.fa")),
            target_placements: PathBuf::from(format!("{s}.target_placements.tsv")),
            target_summary: PathBuf::from(format!("{s}.target_summary.json")),
            target_pseudo: PathBuf::from(format!("{s}.target_pseudo.fa")),
            target_pseudo_gff: PathBuf::from(format!("{s}.target_pseudo.gff3")),
            target_predict: PathBuf::from(format!("{s}.target_predict.fa")),
            target_purged: PathBuf::from(format!("{s}.target_purged.fa")),
            target_alleles: PathBuf::from(format!("{s}.target_alleles.tsv")),
            target_het: PathBuf::from(format!("{s}.target_het.tsv")),
            target_pseudo_alt: PathBuf::from(format!("{s}.target_pseudo_alt.fa")),
            target_pseudo_alt_gff: PathBuf::from(format!("{s}.target_pseudo_alt.gff3")),
            target_novel: PathBuf::from(format!("{s}.target_novel.fa")),
            target_novel_gff: PathBuf::from(format!("{s}.target_novel.gff3")),
            target_novel_alt: PathBuf::from(format!("{s}.target_novel_alt.fa")),
            target_novel_alt_gff: PathBuf::from(format!("{s}.target_novel_alt.gff3")),
            target_novel_alleles: PathBuf::from(format!("{s}.target_novel_alleles.tsv")),
            target_gene_manifest: PathBuf::from(format!("{s}.target_gene_manifest.tsv")),
        })
    }
}

fn assemble(cfg: &Config, art: &Artifacts, t: &mut Instant) -> Result<Assembly, Box<dyn Error>> {
    // ---- 重分析：直接载入 contigs（跳过计数/组装） ----
    if let Some(cpath) = &cfg.contigs {
        if !cpath.exists() {
            return Err(format!("contigs 文件不存在: {}", cpath.display()).into());
        }
        let unitigs = load_contigs(cpath, cfg.k)?;
        let total: u64 = unitigs.iter().map(|u| u.seq.len() as u64).sum();
        eprintln!(
            "[reseq2gene] 重分析模式: 载入 contigs {} 条 / {} bp（跳过计数与组装）",
            unitigs.len(),
            total
        );
        log_stage(t, "load-contigs");
        let links = match &cfg.links {
            Some(p) => {
                if !p.exists() {
                    return Err(format!("links 文件不存在: {}", p.display()).into());
                }
                let v = read_scaffold_links(p)?;
                eprintln!("[reseq2gene] 恢复 PE 链接 {} 条 ← {}", v.len(), p.display());
                v
            }
            None => Vec::new(),
        };
        let mut scaf_lens: Vec<u64> = unitigs.iter().map(|u| u.seq.len() as u64).collect();
        scaf_lens.sort_unstable_by(|a, b| b.cmp(a));
        let coverage_peak = cfg
            .coverage_peak
            .or_else(|| read_coverage_peak(cpath))
            .unwrap_or(0.0);
        if coverage_peak > 0.0 {
            eprintln!("[reseq2gene] 覆盖峰 λ={coverage_peak:.1}（等位覆盖度门控）");
        }
        return Ok(Assembly {
            unitigs,
            hs: None,
            min_cov: 0,
            coverage_peak,
            scaf_stats: None,
            scaf_lens,
            scaf_links: links,
            reads: None,
            graveyard: None,
        });
    }

    // ---- 1. 输入 ----
    let mut paths: Vec<PathBuf> = Vec::new();
    paths.extend(cfg.left.iter().cloned());
    paths.extend(cfg.right.iter().cloned());
    paths.extend(cfg.single.iter().cloned());
    for p in &paths {
        if !p.exists() {
            return Err(format!("输入文件不存在: {}", p.display()).into());
        }
    }
    eprintln!("[reseq2gene] 输入文件 {} 个", paths.len());

    // ---- 2. 计数 ----
    // PE 输入且左右文件数一致时，成对读入并按 --read-cache 形态缓存解码后的
    // reads（ram 常驻 / disk 流式写盘），scaffolding/补洞/局部组装直接复用
    // → 整份 FASTQ 只解压/解析一次。
    let choice = if cfg.no_read_cache {
        CacheChoice::None
    } else {
        cfg.read_cache
    };
    let cache_dir = cfg.temp_dir.clone().unwrap_or_else(|| {
        art.fasta
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| std::path::Path::new("."))
            .to_path_buf()
    });
    let mode = match choice {
        CacheChoice::Auto | CacheChoice::Ram => ReadCacheMode::Ram,
        CacheChoice::Disk => ReadCacheMode::Disk(cache_dir.clone()),
        CacheChoice::None => ReadCacheMode::None,
    };
    let paired_cache = !matches!(mode, ReadCacheMode::None)
        && matches!(cfg.seq_type, SeqType::Fq)
        && !cfg.right.is_empty()
        && cfg.right.len() == cfg.left.len();
    // sketch 后端判定：显式指定，或 --max-mem < 24 GB 且 auto 时自动启用。
    // 硬约束：min_cov 显式 ≤2 时不可用（门控表没有真 count-2），回退 memory；
    // 非 PE-fastq 输入同样回退（门控只接在成对缓存路径上）。
    let min_cov_blocks_sketch = matches!(cfg.min_cov, Some(c) if c <= 2);
    let forced_by_maxmem = cfg
        .max_mem_bytes
        .map_or(false, |m| m < 24 * 1024 * 1024 * 1024);
    let want_sketch = match cfg.count_backend {
        CountBackend::Sketch => true,
        CountBackend::Auto if forced_by_maxmem => true,
        _ => false,
    };
    let use_sketch = want_sketch
        && paired_cache
        && !min_cov_blocks_sketch
        && matches!(cfg.count_backend, CountBackend::Sketch | CountBackend::Auto);
    if want_sketch && !use_sketch {
        let why = if !paired_cache {
            "输入不是成对 FASTQ"
        } else if min_cov_blocks_sketch {
            "--min-cov ≤2（门控表无法表达）"
        } else {
            "与 --count-backend bucket 冲突"
        };
        eprintln!("[reseq2gene] 警告: sketch 后端不可用（{why}），回退 memory 精确表");
    }
    let (counter, mut cached_reads): (ShardedCounter, Option<ReadCache>) = if paired_cache {
        let cc = CountConfig {
            paths: &[],
            seq_type: cfg.seq_type,
            k: cfg.k,
            threads: cfg.cpu,
        };
        let (c, r) = if use_sketch {
            let est = cfg.sketch_distinct.unwrap_or_else(|| {
                let bytes: u64 = cfg
                    .left
                    .iter()
                    .chain(cfg.right.iter())
                    .map(|p| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0))
                    .sum();
                // distinct ≈ 出现数(≈体积×4) × 0.25 = 体积字节数（经验：高错误 PE）；
                // 有 --max-mem 时 BF 总内存（≈est×1.2 B）封顶为其 1/4，
                // 欠配只推高假阳率（日志可见），不会爆内存
                let mut e = bytes;
                if let Some(m) = cfg.max_mem_bytes {
                    e = e.min(m / 5);
                }
                e.max(1 << 24) as usize
            });
            let q = (cfg.bf_fpr.clamp(1e-6, 0.1) as f64).sqrt();
            eprintln!(
                "[reseq2gene] sketch 后端: Bloom 门控 solid-only（预算 {est} 键，单过滤器 fp≈{q:.3}，BF≈{} MB）",
                est * 12 / 10 / (1 << 20)
            );
            reseq_kmer::sketch::count_pairs_sketch(
                &cc, &cfg.left, &cfg.right, &mode, cfg.bf_fpr, est,
            )?
        } else {
            count_pairs_cached(&cc, &cfg.left, &cfg.right, &mode)?
        };
        let where_ = match choice {
            CacheChoice::Disk => format!("disk 流式，目录 {}", cache_dir.display()),
            _ => "RAM".into(),
        };
        if let Some(cache) = &r {
            eprintln!(
                "[reseq2gene] reads 缓存 {} 对（{where_}，供后续复用）",
                cache.len()
            );
        }
        (c, r)
    } else {
        let counter: ShardedCounter = count_inputs(&CountConfig {
            paths: &paths,
            seq_type: cfg.seq_type,
            k: cfg.k,
            threads: cfg.cpu,
        })?;
        (counter, None)
    };
    log_stage(t, "count");
    let table_gb = counter.slots() as f64 * 10.0 / 1e9;
    eprintln!(
        "[reseq2gene] distinct k-mers={} 计数表≈{:.2} GB ({} 槽)",
        counter.len(),
        table_gb,
        counter.slots()
    );
    if let Some(limit) = cfg.max_mem_bytes {
        if (table_gb * 1e9) as u64 > limit {
            eprintln!(
                "[reseq2gene] WARNING: 计数表超过 --max-mem（{:.2} GB > {:.2} GB）；可考虑 --count-backend bucket，当前 --max-mem 仍为 advisory",
                table_gb,
                limit as f64 / 1e9
            );
        }
    }

    // ---- 3. 直方图 / 阈值 ----
    let hs = hist::analyze(&counter);
    log_stage(t, "histogram");
    let min_cov: u16 = cfg
        .min_cov
        .unwrap_or(hs.cutoff.min(u16::MAX as u64) as u16)
        .max(1);
    eprintln!(
        "[reseq2gene] lambda={} cutoff(auto)={} 采用 min_cov={} solid={} 基因组粗估={} bp",
        hs.lambda, hs.cutoff, min_cov, hs.solid_kmers, hs.genome_size
    );

    if cfg.cov_hist {
        hist::write_histogram_tsv(&art.hist, &hs.histogram, 4096)?;
        eprintln!("[reseq2gene] 直方图 → {}", art.hist.display());
    }

    // ---- 4. unitig（direct 或分桶路径；两者输出严格等价） ----
    let solid = SolidView {
        inner: &counter,
        min_cov,
    };
    let mut unitigs = match cfg.count_backend {
        CountBackend::Memory | CountBackend::Auto | CountBackend::Sketch => {
            build_unitigs(&solid, cfg.k)
        }
        CountBackend::Bucket => {
            let ml = cfg.bucket_bits.min(cfg.k as u32) as usize;
            eprintln!(
                "[reseq2gene] 分桶路径: minimizer ℓ={} (逻辑桶≈4^{}={})",
                ml,
                ml,
                4u64.pow(ml as u32)
            );
            reseq_graph::bucket::build_unitigs_bucketed(
                &counter,
                &reseq_graph::bucket::BucketParams {
                    k: cfg.k,
                    minimizer_len: ml,
                    min_cov,
                },
            )
        }
    };
    log_stage(t, "unitig");
    eprintln!("[reseq2gene] 原始 unitig={}", unitigs.len());
    // 计数表只服务于 unitig 构建；后面 cleanup/scaffold/target 不再需要，
    // 这里立即释放（实测数据约 21.5 GB），避免与后续阶段峰值叠加。
    drop(counter);

    // ---- 5. 清理 ----
    let mut graveyard: Option<Graveyard> = None;
    if !cfg.no_cleanup {
        let mut p = CleanupParams::defaults(cfg.k);
        if let Some(v) = cfg.min_tip_len {
            p.min_tip_len = v;
        }
        if let Some(v) = cfg.bubble_len {
            p.bubble_len = v;
        }
        if cfg.pan_graph_assist && cfg.species.len() >= 2 {
            // 延迟裁决（--pan-graph-assist）：cleanup 败者带判因入坟场账本，
            // Phase B 后按 pan 期望存在性裁决是否复活（判决同 cleanup，幸存序
            // 逐元素一致 → 关闭时默认路径逐字节不变）。
            let (kept, gy) = cleanup_with_ledger(unitigs, &p);
            unitigs = kept;
            eprintln!(
                "[reseq2gene] pan-graph-assist: 坟场账本 {} 条（cleanup 败者延迟裁决，min_len={}）",
                gy.entries.len(),
                cfg.pan_graph_assist_min_len
            );
            graveyard = Some(gy);
        } else {
            unitigs = cleanup(unitigs, &p);
        }
        log_stage(t, "cleanup");
    }

    // ---- 6. PE scaffolding ----
    output::sort_by_length_desc(&mut unitigs);
    let mut scaf_stats: Option<ScaffoldStats> = None;
    let mut scaf_links: Vec<ScaffoldLink> = Vec::new();
    let mut scaf_lens: Vec<u64> = Vec::new();
    if !cfg.no_scaffold && !cfg.left.is_empty() {
        let sp = ScaffoldParams {
            k: cfg.k,
            min_support: cfg.scaffold_min_support,
            max_gap: cfg.scaffold_max_gap,
            max_overlap: 1000,
            insert_mean: cfg.insert,
            insert_sd: cfg.insert_sd,
            max_mismatch: 4,
            max_insert: 100_000,
            batch_size: 4096,
        };
        let res = if let Some(reads) = &cached_reads {
            scaffold_from_pair_source(&unitigs, reads, &sp)
        } else {
            scaffold_contigs(&unitigs, &cfg.left, &cfg.right, &sp)?
        };
        log_stage(t, "scaffold");
        eprintln!(
            "[reseq2gene] insert≈{:.1}±{:.1} bp (样本={} {})  候选链接={} 采用={} 放置 contig={}/{}",
            res.stats.insert_mean,
            res.stats.insert_sd,
            res.stats.insert_samples,
            if res.stats.insert_auto {
                "自动估计"
            } else {
                "指定/回退"
            },
            res.stats.links_seen,
            res.stats.links_used,
            res.stats.placed_contigs,
            unitigs.len()
        );
        output::write_scaffolds(&art.scaffolds, &res.scaffolds)?;
        output::write_scaffold_placements(&art.placements, &res.scaffolds)?;
        scaf_lens = res.scaffolds.iter().map(|s| s.seq.len() as u64).collect();
        scaf_lens.sort_unstable_by(|a, b| b.cmp(a));
        let (sn50, sl50) = stats::n50_l50(&scaf_lens);
        eprintln!(
            "[reseq2gene] scaffolds={} total={} bp N50={} L50={} max={} bp gap_bases={}",
            res.scaffolds.len(),
            scaf_lens.iter().sum::<u64>(),
            sn50,
            sl50,
            scaf_lens.first().copied().unwrap_or(0),
            res.stats.gap_bases
        );
        scaf_stats = Some(res.stats);
        scaf_links = res.links;
    } else if !cfg.no_scaffold {
        eprintln!("[reseq2gene] 单端输入：跳过 PE scaffolding");
    }

    // 缓存只在后续还需要 reads 时保留到 target 阶段；否则立即释放。
    if !cfg.run_fill_gaps() && !cfg.run_local_assemble() {
        cached_reads = None;
    }
    let coverage_peak = cfg.coverage_peak.unwrap_or(hs.lambda as f64);
    if let Some(v) = cfg.coverage_peak {
        eprintln!("[reseq2gene] 覆盖峰 λ={v:.1}（用户指定，等位覆盖度门控）");
    }
    Ok(Assembly {
        unitigs,
        hs: Some(hs),
        min_cov,
        coverage_peak,
        scaf_stats,
        scaf_lens,
        scaf_links,
        reads: cached_reads,
        graveyard,
    })
}

fn run() -> Result<(), Box<dyn Error>> {
    match parse_cli(std::env::args())? {
        Cli::Assembly(cfg) => run_assembly(*cfg),
        Cli::Predict(p) => predict::run(*p),
        Cli::Dupscan(d) => run_dupscan(*d),
        Cli::Panorth(p) => run_panorth(*p),
        Cli::Panloci(l) => run_panloci(*l),
    }
}

/// pangenome 第二步：orth 边 ∪ 种内 gang → union-find 全局泛基因座表。
fn run_panloci(cfg: args::PanlociConfig) -> Result<(), Box<dyn Error>> {
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.cpu.max(1))
        .build_global();
    let t0 = Instant::now();
    let python = if !cfg.jcvi_python.is_empty() {
        cfg.jcvi_python.clone()
    } else {
        std::env::var("RESEQ2GENE_JCVI_PYTHON")
            .ok()
            .or_else(|| std::env::var("RESEQ2GENE_PYTHON").ok())
            .unwrap_or_else(|| "python3".into())
    };
    let species: Vec<reseq_graph::panorth::SpeciesInput> = cfg
        .species
        .iter()
        .map(|s| reseq_graph::panorth::SpeciesInput {
            name: s.name.clone(),
            genome: s.genome.clone(),
            gff: s.gff.clone(),
        })
        .collect();
    let dup = reseq_graph::dupscan::DupParams {
        k: cfg.k,
        sketch: cfg.sketch,
        min_jaccard: cfg.min_jaccard,
        window_genes: cfg.window_genes,
        window_bp: cfg.window_bp,
        tandem_bp: cfg.tandem_bp,
    };
    let jcvi = reseq_graph::dupjcvi::JcviParams {
        python,
        workdir: cfg.jcvi_workdir.clone(),
        nmax: cfg.jcvi_nmax,
        percent_overlap: cfg.jcvi_percent_overlap,
        evalue: cfg.jcvi_evalue.clone(),
        keep_work: cfg.jcvi_keep_work,
        sim: dup.clone(),
        threads: cfg.cpu.max(1),
    };
    let p = reseq_graph::panloci::PanlociParams {
        dup,
        backend: cfg.backend.clone(),
        jcvi,
    };
    let (loci, st) = reseq_graph::panloci::run_panloci(&species, &cfg.orth, &p)?;
    reseq_graph::panloci::write_loci(&cfg.output, &loci)?;
    let stat_path = cfg.output.with_extension("stat.tsv");
    reseq_graph::panloci::write_loci_stat(&stat_path, &loci)?;
    eprintln!(
        "[reseq2gene] panloci[{}]: {} 物种（基因 {}/gang {}），orth 边 {}/{}（回映射失败 {}），dup 成员缺失 {} → {} 个 pan-locus（跨物种 {}，多成员 {}）；{:.2}s → {} + {}",
        cfg.backend,
        cfg.species.len(),
        st.genes.iter().map(usize::to_string).collect::<Vec<_>>().join("/"),
        st.gangs.iter().map(usize::to_string).collect::<Vec<_>>().join("/"),
        st.orth_used,
        st.orth_used + st.orth_unmapped,
        st.orth_unmapped,
        st.dup_unmapped,
        st.loci,
        st.multi_species,
        st.multi_member,
        t0.elapsed().as_secs_f64(),
        cfg.output.display(),
        stat_path.display(),
    );
    Ok(())
}

/// pangenome 第一步：多基因组两两直系同源（LAST + RBH，见 PANORTH_HELP）。
fn run_panorth(cfg: args::PanConfig) -> Result<(), Box<dyn Error>> {
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.cpu.max(1))
        .build_global();
    let t0 = Instant::now();
    let python = if !cfg.python.is_empty() {
        cfg.python.clone()
    } else {
        std::env::var("RESEQ2GENE_JCVI_PYTHON")
            .ok()
            .or_else(|| std::env::var("RESEQ2GENE_PYTHON").ok())
            .unwrap_or_else(|| "python3".into())
    };
    let species: Vec<reseq_graph::panorth::SpeciesInput> = cfg
        .species
        .iter()
        .map(|s| reseq_graph::panorth::SpeciesInput {
            name: s.name.clone(),
            genome: s.genome.clone(),
            gff: s.gff.clone(),
        })
        .collect();
    let p = reseq_graph::panorth::PanorthParams {
        python,
        workdir: cfg.workdir.clone(),
        min_id: cfg.min_id,
        evalue: cfg.evalue.clone(),
        threads: cfg.cpu.max(1),
        parallel_pairs: cfg.parallel_pairs,
        keep_work: cfg.keep_work,
    };
    let (edges, st) = reseq_graph::panorth::run_panorth(&species, &p)?;
    let names: Vec<String> = cfg.species.iter().map(|s| s.name.clone()).collect();
    reseq_graph::panorth::write_orth(&cfg.output, &names, &edges)?;
    eprintln!(
        "[reseq2gene] panorth: {} 物种（基因数 {}），比对行 {}，RBH {} 边（identity<{:.0} 丢弃 {}）；{:.2}s → {}",
        names.len(),
        st.genes
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join("/"),
        st.hit_rows,
        st.edges,
        cfg.min_id,
        st.below_id,
        t0.elapsed().as_secs_f64(),
        cfg.output.display(),
    );
    Ok(())
}

/// 独立小步骤：扫参考注释出 gang 分组契约（dupscan 文档见 DUPSCAN_HELP）。
fn run_dupscan(cfg: args::DupConfig) -> Result<(), Box<dyn Error>> {
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.cpu.max(1))
        .build_global();
    let t0 = Instant::now();
    let refs = target::read_reference(&cfg.reference)?;
    let cds = protein::parse_cds(&cfg.gff)?;
    let sim = reseq_graph::dupscan::DupParams {
        k: cfg.k,
        sketch: cfg.sketch,
        min_jaccard: cfg.min_jaccard,
        window_genes: cfg.window_genes,
        window_bp: cfg.window_bp,
        tandem_bp: cfg.tandem_bp,
    };
    let (groups, st) = if cfg.backend == "jcvi" {
        let python = if !cfg.jcvi_python.is_empty() {
            cfg.jcvi_python.clone()
        } else {
            std::env::var("RESEQ2GENE_JCVI_PYTHON")
                .ok()
                .or_else(|| std::env::var("RESEQ2GENE_PYTHON").ok())
                .unwrap_or_else(|| "python3".into())
        };
        let jp = reseq_graph::dupjcvi::JcviParams {
            python,
            workdir: cfg.jcvi_workdir.clone(),
            nmax: cfg.jcvi_nmax,
            percent_overlap: cfg.jcvi_percent_overlap,
            evalue: cfg.jcvi_evalue.clone(),
            keep_work: cfg.jcvi_keep_work,
            sim,
            threads: cfg.cpu.max(1),
        };
        reseq_graph::dupjcvi::scan_jcvi(&refs, &cds, &jp)?
    } else {
        reseq_graph::dupscan::scan(&refs, &cds, &sim)
    };
    let mut dropped = 0usize;
    let groups = reseq_graph::dupscan::resolve_members_to_genes(&cfg.gff, &groups, &mut dropped)?;
    reseq_graph::dupscan::write_groups(&cfg.output, &groups)?;
    let jcvi_note = if cfg.backend == "jcvi" {
        format!(
            "，jcvi 家族 {}（回映射失败 {}）",
            st.jcvi_families, st.jcvi_unknown_ids
        )
    } else {
        String::new()
    };
    eprintln!(
        "[reseq2gene] dupscan[{}]: {} 基因（签名跳过 {}），{} 条边 → {} 个 gang（tandem {} / proximal {}），涉及 {} 基因（transcript→gene 去重丢弃 {} 组）{}；{:.2}s → {}",
        cfg.backend,
        st.genes,
        st.genes_skipped_short,
        st.edges,
        groups.len(),
        groups.iter().filter(|g| g.class == reseq_graph::dupscan::DupClass::Tandem).count(),
        groups.iter().filter(|g| g.class == reseq_graph::dupscan::DupClass::Proximal).count(),
        groups.iter().map(|g| g.members.len()).sum::<usize>(),
        dropped,
        jcvi_note,
        t0.elapsed().as_secs_f64(),
        cfg.output.display(),
    );
    Ok(())
}

/// gang 分组来源：自动扫描（单参考默认）/ `--dup-groups` 文件 / pan-loci
/// 内联分组（pangenome）/ 关闭（`--no-dup-groups`）/ 无。
enum Grouping<'a> {
    None,
    Off,
    Auto,
    File(&'a Path),
    Inline(&'a [reseq_graph::dupscan::DupGroup]),
}

/// `--phase` 分相复用的 gapfill/local-assembly 候选缓存（每画布一份）。
/// 共识 Phase B 收集时填 passage；分相重抽取按 region defs 校验后直接套用。
#[derive(Default)]
struct SpeciesFillCache {
    defs: Vec<(usize, i64, i64)>,
    gapfill: Option<reseq_graph::gapfill::GapFillCache>,
    localasm: Option<reseq_graph::localasm::LocalAsmCache>,
}

enum FillCacheMode<'a> {
    Off,
    Populate(&'a mut SpeciesFillCache),
    Reuse(Option<&'a SpeciesFillCache>),
}

/// 基因区提取·B 段：参考/基因装载 → region 构建 → 摆放 → gapfill/局部组装 → dup 堆回。
/// 不产出任何产物文件（writer 在 `write_target_artifacts`），便于多参考（pangenome）按物种循环。
#[allow(clippy::too_many_arguments)]
fn run_target_phase(
    cfg: &Config,
    unitigs: &[Unitig],
    scaf_links: &[ScaffoldLink],
    cached_reads: Option<&ReadCache>,
    coverage_peak: f64,
    t: &mut Instant,
    refs: &[target::RefRecord],
    gff_path: &Path,
    grouping: Grouping<'_>,
    canvas_tag: Option<&str>,
    gene_drop: Option<&std::collections::BTreeSet<String>>,
    // --pan-graph-assist：pan loci + 画布物种名（只用于 P1 剂量门供给；
    // None = 现状，expect_copies 不设 → purge 逐字节不变）。
    pan_assist: Option<(&[reseq_graph::panloci::PanLocus], &[String])>,
    // --phase：共识 pass Populate 缓存；分相重抽取 Reuse 直接套用。
    fill_cache: FillCacheMode<'_>,
) -> Result<
    (
        target::TargetResult,
        TargetParams,
        Option<reseq_graph::localasm::LocalAsmEvidence>,
    ),
    Box<dyn Error>,
> {
    let t_setup = Instant::now();
    let mut genes = target::parse_gff(gff_path)?;
    // G4 画布裁剪：被裁基因直接不出现在本画布任何常规产物（manifest 单独出
    // unevaluated 行）；实际移除的基因对象随结果透传 TargetResult.pruned_genes。
    let mut pruned: Vec<target::Gene> = Vec::new();
    if let Some(drop) = gene_drop {
        let mut kept = Vec::with_capacity(genes.len());
        for g in std::mem::take(&mut genes) {
            if drop.contains(&g.name) {
                pruned.push(g);
            } else {
                kept.push(g);
            }
        }
        genes = kept;
    }
    eprintln!(
        "[reseq2gene] 基因区提取: 参考 {} 条序列, 注释基因 {} 个{} (flank ±{} bp)",
        refs.len(),
        genes.len(),
        if pruned.is_empty() {
            String::new()
        } else {
            format!("（裁剪 {} → unevaluated）", pruned.len())
        },
        cfg.flank
    );
    // G5' 分段计时（RESEQ_DEBUG_TIMINGS 门控；不落产物，全轨道逐字节不变）
    let tm_gff = t_setup.elapsed().as_secs_f64();
    let mut tm = Instant::now();
    let (regions, skipped) = target::build_regions(&genes, refs, cfg.flank);
    let tm_regions = tm.elapsed().as_secs_f64();
    tm = Instant::now();
    let cds = protein::parse_cds(gff_path)?;
    let tm_cds = tm.elapsed().as_secs_f64();
    eprintln!("[reseq2gene] CDS 记录 {} 条（蛋白招募）", cds.len());
    // --dup-groups / pan-loci 内联分组：把串联/邻位重复的 gene 区并为 gang 域
    // （共识一次，堆回各成员）
    let groups_opt: Option<Vec<reseq_graph::dupscan::DupGroup>> = match grouping {
        Grouping::File(path) => Some(reseq_graph::dupscan::read_groups(path)?),
        Grouping::Inline(gs) => Some(gs.to_vec()),
        Grouping::None | Grouping::Off => None,
        Grouping::Auto => {
            let t_dup = Instant::now();
            let sim = reseq_graph::dupscan::DupParams::default();
            let (groups, st) = if cfg.dup_backend == "jcvi" {
                let python = if cfg.dup_jcvi_python.is_empty() {
                    std::env::var("RESEQ2GENE_JCVI_PYTHON")
                        .ok()
                        .or_else(|| std::env::var("RESEQ2GENE_PYTHON").ok())
                        .unwrap_or_else(|| "python3".into())
                } else {
                    cfg.dup_jcvi_python.clone()
                };
                let jp = reseq_graph::dupjcvi::JcviParams {
                    python,
                    sim: sim.clone(),
                    threads: cfg.cpu.max(1),
                    ..Default::default()
                };
                reseq_graph::dupjcvi::scan_jcvi(refs, &cds, &jp)?
            } else {
                reseq_graph::dupscan::scan(refs, &cds, &sim)
            };
            let mut dropped = 0usize;
            let groups =
                reseq_graph::dupscan::resolve_members_to_genes(gff_path, &groups, &mut dropped)?;
            if groups.is_empty() {
                eprintln!(
                    "[reseq2gene] dup-groups: 自动分组（{}）0 组（无重复，按无分组路径）",
                    cfg.dup_backend
                );
                None
            } else {
                let path =
                    std::path::PathBuf::from(format!("{}.dup_groups.tsv", cfg.output.display()));
                reseq_graph::dupscan::write_groups(&path, &groups)?;
                let tandem = groups
                    .iter()
                    .filter(|g| g.class == reseq_graph::dupscan::DupClass::Tandem)
                    .count();
                let jcvi_note = if cfg.dup_backend == "jcvi" {
                    format!(
                        "，jcvi 家族 {}（回映射失败 {}）",
                        st.jcvi_families, st.jcvi_unknown_ids
                    )
                } else {
                    String::new()
                };
                eprintln!(
                    "[reseq2gene] dup-groups: 自动分组（{}）{} 基因，{} 条边 → {} 组（tandem {} / proximal {}），成员 {}，transcript→gene 丢弃 {}{}；{:.2}s → {}",
                    cfg.dup_backend,
                    st.genes,
                    st.edges,
                    groups.len(),
                    tandem,
                    groups.len() - tandem,
                    groups.iter().map(|g| g.members.len()).sum::<usize>(),
                    dropped,
                    jcvi_note,
                    t_dup.elapsed().as_secs_f64(),
                    path.display()
                );
                Some(groups)
            }
        }
    };
    tm = Instant::now();
    let (regions, mut dup_ann) = match groups_opt.as_deref() {
        Some(groups) => {
            let (regs, ann) = target::merge_gang_regions(&regions, groups, refs);
            eprintln!(
                "[reseq2gene] dup-groups: {} 组应用（吸收非成员 region {}），region {} → {}，成员定位失败 {}（域级共识 + N-only 堆回）",
                ann.merge.groups_applied,
                ann.merge.absorbed_regions,
                ann.merge.regions_in,
                ann.merge.regions_out,
                ann.unresolved_members,
            );
            (regs, Some(ann))
        }
        None => (regions, None),
    };
    if let Some(ann) = dup_ann.as_mut() {
        // dosage 列用样本覆盖峰做分母（λ 未知时列输出 `-`）
        ann.lambda = coverage_peak;
    }
    // G4：裁剪画布上，不在任何 region 内的 CDS（含全部被裁基因）随之出队——
    // 蛋白锚定与 miniprot 查询库不吃未评估位点。判定用 gang 合并**后**的
    // region（合并只加宽区间，判定因此不会更严）。非裁剪画布零改动。
    let tm_gang = tm.elapsed().as_secs_f64();
    tm = Instant::now();
    let cds = if gene_drop.is_some() {
        target::filter_cds_to_regions(&cds, refs, &regions)
    } else {
        cds
    };
    let tm_filt = tm.elapsed().as_secs_f64();
    let mut tp = TargetParams::defaults();
    tp.seed_k = cfg.target_seed_k;
    tp.flank = cfg.flank;
    tp.min_anchors = cfg.target_min_anchors;
    tp.min_majority = if cfg.max_recall && !cfg.min_majority_set {
        0.34
    } else {
        cfg.target_min_majority
    };
    tp.indel_aware_paint = cfg.indel_aware_paint;
    tp.protein_k = cfg.protein_k;
    tp.purge_alleles = !cfg.no_purge_alleles;
    tp.allele_min_identity = cfg.allele_min_identity;
    tp.allele_min_overlap = cfg.allele_min_overlap;
    tp.allele_min_bp = cfg.allele_min_bp;
    tp.allele_min_complexity = cfg.allele_min_complexity;
    tp.allele_max_shift = cfg.allele_max_shift;
    tp.sample_coverage_peak = coverage_peak;
    tp.allele_max_cov_frac = cfg.allele_max_cov_frac;
    // G1：倍性召回时 purge 覆盖门按 P 重参数化（0 = 二倍体语义，字节不变）。
    tp.polyploid = cfg.ploidy;
    // G6：purge 熔断预算（opt-in；默认 0 = 不限的旧行为，产物逐字节）。
    tp.allele_pair_budget = cfg.allele_pair_budget;
    tp.novel_rescue = !cfg.no_novel;
    tp.novel_min_len = cfg.novel_min_len;
    tp.novel_min_orf_aa = cfg.novel_min_orf_aa;
    // G3 起默认开（G2 时期旗标 --spliced 保留为兼容 no-op）——tmpdir/PAF 落盘
    // 按画布定向；此处必已持有注释来源（target 阶段的前提），关通道只剩
    // --no-spliced 一条路。
    if !cfg.no_spliced {
        let mut sp = spliced::SplicedParams {
            bin: cfg.miniprot_bin.clone(),
            cpu: cfg.cpu.max(1),
            min_contig: cfg.spliced_min_contig,
            min_block: cfg.spliced_min_block,
            max_intron: cfg.spliced_max_intron,
            ..spliced::SplicedParams::default()
        };
        sp.tmpdir = cfg
            .output
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(Path::to_path_buf)
            .unwrap_or_default();
        let base = match canvas_tag {
            Some(tag) => format!("{}.{}", cfg.output.display(), tag),
            None => cfg.output.display().to_string(),
        };
        sp.out_paf = PathBuf::from(format!("{base}.spliced.paf"));
        tp.spliced = Some(sp);
    }
    // --pan-graph-assist P1 剂量门：pan 期望拷贝数（跨画布最大成员数）按
    // region 供给等位 purge（N≥2 的 region 覆盖上限 ÷N，串联拷贝不再被误判
    // 为等位而合并，paralog 宁留勿删；N≤1 逐字节等于现行为）。
    // assist 关闭 / 非 pan 路径 = None。
    if let (Some((loci, names)), Some(tag)) = (pan_assist, canvas_tag) {
        let rg: Vec<Vec<&str>> = regions
            .iter()
            .map(|r| r.genes.iter().map(|g| g.name.as_str()).collect())
            .collect();
        tp.expect_copies = Some(reseq_graph::panloci::expect_copies_for_regions(
            loci, names, tag, &rg,
        ));
    }
    let mut res = target::extract_targets_with_links(
        unitigs,
        refs,
        regions,
        &cds,
        scaf_links,
        &tp,
        dup_ann.as_mut(),
    )?;
    res.dup = dup_ann;
    res.pruned_genes = pruned;
    if let Some(sp) = &tp.spliced {
        eprintln!(
            "[reseq2gene] spliced: miniprot 摆放块={} 本通道放置 contig={} 查询库={} 蛋白 PAF→{}",
            res.stats.spliced_placements,
            res.stats.spliced_contigs,
            res.stats.spliced_queries,
            sp.out_paf.display()
        );
    }
    // 剂量列：purge 后的 primary 摆放 cov_mean / λ（摆放不随后续阶段变化）
    tm = Instant::now();
    target::dup_dosage(&mut res, unitigs);
    let tm_dosage = tm.elapsed().as_secs_f64();
    if std::env::var("RESEQ_DEBUG_TIMINGS").is_ok() {
        let g = &res.timings;
        eprintln!(
            "[reseq2gene] target拆解[{}]: gff+裁剪={:.1}s regions={:.1}s cds={:.1}s gang={:.1}s cdsfilt={:.1}s || dna索引={:.1}s dna扫描={:.1}s 蛋白索引={:.1}s 蛋白扫描={:.1}s spliced={:.1}s pe={:.1}s novel={:.1}s purge={:.1}s 投票={:.1}s dosage={:.1}s",
            canvas_tag.unwrap_or("-"),
            tm_gff,
            tm_regions,
            tm_cds,
            tm_gang,
            tm_filt,
            g.dna_index,
            g.dna_scan,
            g.prot_index,
            g.prot_scan,
            g.spliced,
            g.pe,
            g.novel,
            g.purge,
            g.vote,
            tm_dosage
        );
    }
    res.stats.genes_skipped_unknown_seqid = skipped;
    log_stage(t, "target");
    let (read_left, read_right): (&[std::path::PathBuf], &[std::path::PathBuf]) =
        if !cfg.left.is_empty() {
            (cfg.left.as_slice(), cfg.right.as_slice())
        } else {
            (cfg.single.as_slice(), &[])
        };
    // --phase 缓存解析：Populate 记录 region defs 并收集；Reuse 先校验 defs 一致。
    let fill_defs: Vec<(usize, i64, i64)> = res
        .regions
        .iter()
        .map(|r| (r.def.seqid_idx, r.def.start, r.def.end))
        .collect();
    let (mut pop_cache, reuse_cache): (Option<&mut SpeciesFillCache>, Option<&SpeciesFillCache>) =
        match fill_cache {
            FillCacheMode::Off => (None, None),
            FillCacheMode::Populate(c) => {
                c.defs = fill_defs;
                c.gapfill = None;
                c.localasm = None;
                (Some(c), None)
            }
            FillCacheMode::Reuse(Some(c)) if c.defs == fill_defs => (None, Some(c)),
            FillCacheMode::Reuse(_) => (None, None),
        };
    let mut read_cols_ev: Option<reseq_graph::gapfill::ReadColumnCounts> = None;
    if cfg.run_fill_gaps() {
        if read_left.is_empty() {
            eprintln!("[reseq2gene] --fill-gaps 需要 reads 输入（--left/--single），已跳过");
        } else {
            let gp = reseq_graph::gapfill::GapFillParams {
                k: if cfg.fill_k == 0 {
                    cfg.target_seed_k
                } else {
                    cfg.fill_k
                },
                min_depth: cfg.fill_min_depth,
                min_frac: cfg.fill_min_frac,
                anchor_source: if cfg.fill_self_anchor {
                    reseq_graph::gapfill::AnchorSource::Target
                } else {
                    reseq_graph::gapfill::AnchorSource::Reference
                },
                ref_fallback: cfg.fill_ref_bait,
                ..Default::default()
            };
            let mut cols_opt: Option<reseq_graph::gapfill::ReadColumnCounts> = None;
            let gs = if let Some(gc) = reuse_cache.and_then(|c| c.gapfill.as_ref()) {
                // --phase 分相重抽取：直接套用共识 pass 的 read 候选缓存
                eprintln!("[reseq2gene] gapfill: 复用共识 pass 候选缓存");
                gc.apply(&mut res.regions)
            } else if cfg.ploidy_read_ref {
                let (gs, cols) = if let Some(cache) = &cached_reads {
                    reseq_graph::gapfill::fill_region_gaps_cached_with_columns(
                        &mut res.regions,
                        refs,
                        cache,
                        &gp,
                    )?
                } else {
                    reseq_graph::gapfill::fill_region_gaps_with_columns(
                        &mut res.regions,
                        refs,
                        read_left,
                        read_right,
                        cfg.seq_type,
                        &gp,
                    )?
                };
                cols_opt = Some(cols);
                gs
            } else if let Some(c) = pop_cache.as_mut() {
                let (gs, gc) = if let Some(cache) = &cached_reads {
                    reseq_graph::gapfill::fill_region_gaps_cached_collect(
                        &mut res.regions,
                        refs,
                        cache,
                        &gp,
                    )?
                } else {
                    reseq_graph::gapfill::fill_region_gaps_collect(
                        &mut res.regions,
                        refs,
                        read_left,
                        read_right,
                        cfg.seq_type,
                        &gp,
                    )?
                };
                c.gapfill = Some(gc);
                eprintln!("[reseq2gene] gapfill: 已收集候选缓存（供 --phase 重抽取复用）");
                gs
            } else {
                if let Some(cache) = &cached_reads {
                    reseq_graph::gapfill::fill_region_gaps_cached(
                        &mut res.regions,
                        refs,
                        cache,
                        &gp,
                    )?
                } else {
                    reseq_graph::gapfill::fill_region_gaps(
                        &mut res.regions,
                        refs,
                        read_left,
                        read_right,
                        cfg.seq_type,
                        &gp,
                    )?
                }
            };
            if let Some(c) = cols_opt {
                read_cols_ev = Some(c);
            }
            res.stats.gap_fill = true;
            res.stats.gap_fill_reads = gs.reads;
            res.stats.gap_fill_anchored = gs.anchored_reads;
            res.stats.gap_fill_positions = gs.filled_positions;
            res.stats.gap_fill_regions = gs.regions_touched;
            res.stats.covered_bp = res.regions.iter().map(|r| r.covered).sum();
            log_stage(t, "gapfill");
            eprintln!(
                "[reseq2gene] reads 补洞: reads={} 锚定={} 填补={} bp regions={}（只填 N，不改已有 contig 碱基）",
                gs.reads, gs.anchored_reads, gs.filled_positions, gs.regions_touched
            );
        }
    }
    let mut local_ev: Option<reseq_graph::localasm::LocalAsmEvidence> = None;
    if cfg.run_local_assemble() {
        if read_left.is_empty() {
            eprintln!("[reseq2gene] --local-assemble 需要 reads 输入（--left/--single），已跳过");
        } else {
            let lp = reseq_graph::localasm::LocalAsmParams {
                k: cfg.local_k,
                min_cov: cfg.local_min_cov,
                min_reads: cfg.local_min_reads,
                min_contig_bp: cfg.local_min_contig,
                max_branch: cfg.local_max_branch,
                anchor_k: cfg.target_seed_k,
                collect_evidence: cfg.ploidy > 0 && !cfg.ploidy_regions,
                collect_phase: cfg.ploidy > 0 && cfg.ploidy_read_phase,
                ..Default::default()
            };
            let tmp = std::path::PathBuf::from(format!("{}.local_asm", cfg.output.display()));
            let ls = if let Some(lc) = reuse_cache.and_then(|c| c.localasm.as_ref()) {
                // --phase 分相重抽取：直接套用共识 pass 的 local-assembly 候选缓存
                eprintln!("[reseq2gene] local-asm: 复用共识 pass 候选缓存");
                lc.apply(&mut res.regions, &lp)
            } else if let Some(c) = pop_cache.as_mut() {
                if !lp.collect_evidence && !lp.collect_phase {
                    let (ls, lc) = if let Some(cache) = &cached_reads {
                        reseq_graph::localasm::local_assemble_regions_cached_collect(
                            &mut res.regions,
                            refs,
                            cache,
                            &tmp,
                            &lp,
                            unitigs,
                        )?
                    } else {
                        reseq_graph::localasm::local_assemble_regions_collect(
                            &mut res.regions,
                            refs,
                            read_left,
                            read_right,
                            cfg.seq_type,
                            &tmp,
                            &lp,
                            unitigs,
                        )?
                    };
                    c.localasm = Some(lc);
                    eprintln!("[reseq2gene] local-asm: 已收集候选缓存（供 --phase 重抽取复用）");
                    ls
                } else {
                    let (ls, lev) = if let Some(cache) = &cached_reads {
                        reseq_graph::localasm::local_assemble_regions_cached_with_evidence(
                            &mut res.regions,
                            refs,
                            cache,
                            &tmp,
                            &lp,
                            unitigs,
                        )?
                    } else {
                        reseq_graph::localasm::local_assemble_regions_with_evidence(
                            &mut res.regions,
                            refs,
                            read_left,
                            read_right,
                            cfg.seq_type,
                            &tmp,
                            &lp,
                            unitigs,
                        )?
                    };
                    if lp.collect_evidence {
                        local_ev = Some(lev);
                    }
                    ls
                }
            } else {
                let (ls, lev) = if let Some(cache) = &cached_reads {
                    reseq_graph::localasm::local_assemble_regions_cached_with_evidence(
                        &mut res.regions,
                        refs,
                        cache,
                        &tmp,
                        &lp,
                        unitigs,
                    )?
                } else {
                    reseq_graph::localasm::local_assemble_regions_with_evidence(
                        &mut res.regions,
                        refs,
                        read_left,
                        read_right,
                        cfg.seq_type,
                        &tmp,
                        &lp,
                        unitigs,
                    )?
                };
                if lp.collect_evidence {
                    local_ev = Some(lev);
                }
                ls
            };
            res.stats.local_asm = true;
            res.stats.local_asm_reads = ls.reads_binned;
            res.stats.local_asm_contigs = ls.contigs;
            res.stats.local_asm_contig_bp = ls.contig_bp;
            res.stats.local_asm_positions = ls.filled_positions;
            res.stats.local_asm_regions = ls.regions_filled;
            res.stats.covered_bp = res.regions.iter().map(|r| r.covered).sum();
            log_stage(t, "local-asm");
            eprintln!(
                "[reseq2gene] 局部组装: reads_seen={} 分箱={} pairs={} 尝试 regions={} 有 contig={} contigs={} bp={} 填补={} bp regions={}",
                ls.reads_seen,
                ls.reads_binned,
                ls.pairs_binned,
                ls.regions_attempted,
                ls.regions_with_contigs,
                ls.contigs,
                ls.contig_bp,
                ls.filled_positions,
                ls.regions_filled
            );
        }
    }
    if let Some(cols) = read_cols_ev {
        let ev = local_ev.get_or_insert_with(Default::default);
        ev.read_cols = Some(cols);
    }
    if res.dup.is_some() {
        let bs = target::gang_backfill(&mut res);
        log_stage(t, "dup-backfill");
        let ann = res.dup.as_ref().unwrap();
        eprintln!(
            "[reseq2gene] dup 堆回: 借共识基因={} 填补={} bp regions={}（只填 N，manifest dup_share=shared）",
            bs.genes_filled, bs.filled_bp, bs.regions_touched
        );
        eprintln!(
            "[reseq2gene] dup 相位: 同组豁免 purge 判定={} 次，已标 hap 成员={}，剂量成员={}（dup_dosage = 成员体摆放 cov_mean/λ，λ={:.1}）",
            ann.purge_exempt,
            ann.hap.len(),
            ann.dosage.len(),
            ann.lambda,
        );
    }
    let frac = if res.stats.total_region_bp == 0 {
        0.0
    } else {
        res.stats.covered_bp as f64 / res.stats.total_region_bp as f64
    };
    eprintln!(
        "[reseq2gene] 基因区: regions={} 有contig={} 缺失={} 覆盖={:.1}% 放置={} 锚定 contig={} (dna={} protein={} pe={}) 未知 seqid 跳过基因={}",
        res.stats.num_regions,
        res.stats.regions_with_contigs,
        res.stats.missing_regions,
        frac * 100.0,
        res.stats.placements,
        res.stats.contigs_placed,
        res.stats.dna_placements,
        res.stats.protein_placements,
        res.stats.pe_placements,
        skipped
    );
    Ok((res, tp, local_ev))
}

/// 单画布倍性召回 worker（单参考与 pan 共用）：按声明 P 对 regions 召回。
/// 返回 (params, seqid 名, 召回表, λ̂)；产物落盘由调用方负责（单/pan 布局不同）。
/// 同源池比对必须拿参考文件真字节——`TargetRegion.seq` 是摆放列投票的样本共识
/// （第三课），杂合区 N 会与等位臂自我相似导致误判纯合。
fn ploidy_recall_canvas(
    cfg: &Config,
    res: &target::TargetResult,
    refs: &[target::RefRecord],
    unitigs: &[Unitig],
    coverage_peak: f64,
) -> (
    reseq_graph::ploidy::PloidyParams,
    Vec<String>,
    Vec<reseq_graph::ploidy::LocusRecall>,
    f64,
) {
    use reseq_graph::ploidy::{self, PloidyParams};
    let pp = PloidyParams {
        ploidy: cfg.ploidy,
        min_dosage: cfg.ploidy_min_dosage,
        // 体域 = def 收缩 flank（区域由 gene±flank 合并而来；合并区多出的基因间
        // 段是共线内容，由同源池兜住），侧翼共线性不入剂量。
        body_shrink: cfg.flank.max(0),
        ref_allele: !cfg.no_ploidy_ref_allele,
        ..PloidyParams::default()
    };
    // 真参考窗口字节（同源池比对专用；`TargetRegion.seq` 是样本共识不可用）。
    let refwin = |ri: usize| -> Option<Vec<u8>> {
        let r = res.regions.get(ri)?;
        let rec = refs.get(r.def.seqid_idx)?;
        let a = r.def.start.max(0) as usize;
        let b = (r.def.end.max(0) as usize).min(rec.seq.len());
        let win = (r.def.end - r.def.start).max(0) as usize;
        (b - a >= win).then(|| rec.seq[a..a + win].to_ascii_uppercase())
    };
    let (recalls, lam_est) = ploidy::recall_regions(
        &res.regions,
        &res.purge,
        unitigs,
        &pp,
        coverage_peak,
        refwin,
    );
    let names: Vec<String> = refs.iter().map(|r| r.accession.clone()).collect();
    (pp, names, recalls, lam_est)
}

/// 基因级 ploidy（默认；`--ploidy-regions` 才回旧区域级）：每个基因一个 locus（体域 = 基因体，
/// body_shrink 强制 0），证据按基因体切分并优先用 `DupAnnotation.hap` 归属。
fn ploidy_recall_genes_canvas(
    cfg: &Config,
    res: &target::TargetResult,
    refs: &[target::RefRecord],
    unitigs: &[Unitig],
    extra: Option<&reseq_graph::localasm::LocalAsmEvidence>,
    coverage_peak: f64,
) -> (
    reseq_graph::ploidy::PloidyParams,
    Vec<String>,
    Vec<reseq_graph::ploidy::GeneLocusMeta>,
    Vec<reseq_graph::ploidy::LocusRecall>,
    f64,
) {
    use reseq_graph::ploidy::{self, PloidyParams};
    let pp = PloidyParams {
        ploidy: cfg.ploidy,
        min_dosage: cfg.ploidy_min_dosage,
        body_shrink: 0,
        // 基因级默认启用短 contig 证据门（整条落在短基因体内即可入证据，
        // 体域 ≤500bp 才开启以避免长基因碎片两两比较爆炸）；区域级旧视图
        // 保持默认 0（逐字节旧口径）。
        short_overlap_bp: 30,
        short_gene_max_bp: 500,
        ref_allele: !cfg.no_ploidy_ref_allele,
        read_ref: cfg.ploidy_read_ref,
        ..PloidyParams::default()
    };
    let refwin_gene = |seqid_idx: usize, s: i64, e: i64| -> Option<Vec<u8>> {
        let rec = refs.get(seqid_idx)?;
        if s < 0 || e <= s || e as usize > rec.seq.len() {
            return None;
        }
        Some(rec.seq[s as usize..e as usize].to_ascii_uppercase())
    };
    let (genes, recalls, lam_est) = ploidy::recall_gene_regions(
        &res.regions,
        &res.purge,
        unitigs,
        extra,
        &pp,
        coverage_peak,
        refwin_gene,
        res.dup.as_ref(),
    );
    let names: Vec<String> = refs.iter().map(|r| r.accession.clone()).collect();
    (pp, names, genes, recalls, lam_est)
}

/// ploidy JSON 注入面需要的计数集（聚成快照结构，参数面不涨）。
struct PloidyJson {
    lam: f64,
    nrow: usize,
    recalled: usize,
    collapsed: usize,
    ambig: usize,
    top2: Option<(usize, usize, usize)>,
}

/// 把 ploidy_* 键追加进 target_summary JSON（`rfind("}\n")` 注入制式；
/// 默认路径 JSON 不含这些键——旁路承诺）。
fn ploidy_json_inject(
    cfg: &Config,
    summary: &std::path::Path,
    j: PloidyJson,
) -> std::io::Result<()> {
    let (ploidy, min_dosage) = (cfg.ploidy, cfg.ploidy_min_dosage);
    // G7 top2 视图开启时追加三键；关时 extra 为空串——JSON 与基线逐字节。
    let extra = match j.top2 {
        Some((rows, pairs, ties)) => format!(
            ",\n  \"ploidy_top2_rows\": {rows},\n  \"ploidy_top2_pairs\": {pairs},\n  \
             \"ploidy_top2_sub_ties\": {ties}"
        ),
        None => String::new(),
    };
    if let Ok(js) = std::fs::read_to_string(summary) {
        let block = format!(
            concat!(
                ",\n",
                "  \"ploidy_ploidy\": {p},\n",
                "  \"ploidy_lambda\": {ce:.2},\n",
                "  \"ploidy_loci\": {n},\n",
                "  \"ploidy_recalled\": {r},\n",
                "  \"ploidy_collapsed\": {c},\n",
                "  \"ploidy_ambig\": {a},\n",
                "  \"ploidy_min_dosage\": {md}{extra}\n"
            ),
            p = ploidy,
            ce = j.lam,
            n = j.nrow,
            r = j.recalled,
            c = j.collapsed,
            a = j.ambig,
            md = min_dosage,
            extra = extra,
        );
        if let Some(close) = js.rfind("}\n") {
            let mut js = js;
            js.insert_str(close, &block);
            std::fs::write(summary, js)?;
        }
    }
    Ok(())
}

/// 基因区提取·D 段：全套 target_* 产物 writer（与单物种旧格式一致）。
/// G1：`--ploidy P` 位点召回旁路（单参考）。证据 = 幸存摆放 ∪ purge 快照，
/// 四律判定见 reseq_graph::ploidy 模块注释。旁路语义：`out.target_*` 全套
/// 共识产物照常先行落盘，本函数只新增 ploidy 表/等位 fasta 两文件并给
/// summary JSON 注入 ploidy_* 键（条件块制式，默认路径 JSON 不变）。
fn run_ploidy_single(
    cfg: &Config,
    art: &Artifacts,
    res: &target::TargetResult,
    refs: &[target::RefRecord],
    unitigs: &[Unitig],
    extra: Option<&reseq_graph::localasm::LocalAsmEvidence>,
    coverage_peak: f64,
) -> Result<(), Box<dyn Error>> {
    use reseq_graph::ploidy::{self, Verdict};
    enum Loci {
        Regions,
        Genes(Vec<reseq_graph::ploidy::GeneLocusMeta>),
    }
    // 默认基因级；--ploidy-regions 回旧区域级视图（--ploidy-genes 仅兼容 no-op）。
    let (pp, names, recalls, lam_est, loci) = if !cfg.ploidy_regions {
        let (pp, names, genes, recalls, lam) =
            ploidy_recall_genes_canvas(cfg, res, refs, unitigs, extra, coverage_peak);
        (pp, names, recalls, lam, Loci::Genes(genes))
    } else {
        let (pp, names, recalls, lam) =
            ploidy_recall_canvas(cfg, res, refs, unitigs, coverage_peak);
        (pp, names, recalls, lam, Loci::Regions)
    };
    let tsv = std::path::PathBuf::from(format!("{}.ploidy.tsv", cfg.output.display()));
    let fa = std::path::PathBuf::from(format!("{}.ploidy_alleles.fa", cfg.output.display()));
    let (nrow, nrec) = match &loci {
        Loci::Regions => ploidy::write_ploidy_tsv(&tsv, &names, &res.regions, &recalls, &pp)?,
        Loci::Genes(genes) => ploidy::write_ploidy_tsv_genes(&tsv, &names, genes, &recalls, &pp)?,
    };
    let cnt = |v: Verdict| recalls.iter().filter(|r| r.verdict == v).count();
    let ngenes: usize = res.regions.iter().map(|r| r.def.genes.len()).sum();
    let rmin = res
        .regions
        .iter()
        .map(|r| r.def.genes.len())
        .min()
        .unwrap_or(0);
    let rmax = res
        .regions
        .iter()
        .map(|r| r.def.genes.len())
        .max()
        .unwrap_or(0);
    eprintln!(
        "[reseq2gene] ploidy: P={} λ̂={:.1}｜recalled {} collapsed {} single {} lowdepth {} absence {} ambig {}（表 {} 行）",
        cfg.ploidy,
        lam_est,
        cnt(Verdict::Recalled),
        cnt(Verdict::Collapsed),
        cnt(Verdict::Single),
        cnt(Verdict::LowDepth),
        cnt(Verdict::Absence),
        cnt(Verdict::Ambig),
        nrow,
    );
    match &loci {
        Loci::Regions => eprintln!(
            "[reseq2gene] ploidy: 判定单位=参考区域——{} 个基因合并为 {} 个区域（每区 {}–{} 个）；区域级 verdict 见 ploidy.tsv，基因覆盖见 target_gene_manifest.tsv",
            ngenes,
            res.regions.len(),
            rmin,
            rmax
        ),
        Loci::Genes(_) => eprintln!(
            "[reseq2gene] ploidy: 判定单位=单个基因——{} 个基因（每个基因一个 locus）",
            recalls.len()
        ),
    }
    if cfg.ploidy_all {
        let nfa = match &loci {
            Loci::Regions => ploidy::write_ploidy_alleles(&fa, &names, &res.regions, &recalls)?,
            Loci::Genes(genes) => ploidy::write_ploidy_alleles_genes(&fa, &names, genes, &recalls)?,
        };
        eprintln!(
            "[reseq2gene] ploidy: 全量等位序列 {} 条 → {}",
            nfa,
            fa.display()
        );
    }
    let tsv2 = std::path::PathBuf::from(format!("{}.ploidy_top2.tsv", cfg.output.display()));
    let s1 = std::path::PathBuf::from(format!("{}.sub1.fa", cfg.output.display()));
    let s2 = std::path::PathBuf::from(format!("{}.sub2.fa", cfg.output.display()));
    let (trow, tpair, ttie) = match &loci {
        Loci::Regions => {
            ploidy::write_ploidy_top2(&tsv2, &s1, &s2, &names, &res.regions, &recalls)?
        }
        Loci::Genes(genes) => {
            ploidy::write_ploidy_top2_genes(&tsv2, &s1, &s2, &names, genes, &recalls)?
        }
    };
    eprintln!(
        "[reseq2gene] ploidy-top2: 代表视图 {} 个位点（成对 {}，其中 sub_tie {}；collapsed/single 只出一条、lowdepth/absence/ambig 不进表）→ {}；sub1.fa {} 条 / sub2.fa {} 条（每对一条进 sub1、一条进 sub2）",
        trow,
        tpair,
        ttie,
        tsv2.display(),
        tpair,
        tpair
    );
    eprintln!(
        "[reseq2gene] ploidy-top2: sub1=近参考侧、sub2=远侧——按位点局部标签、非全基因组分相亚基因组；准确归属请用 sub1/sub2 建多物种单基因树"
    );
    ploidy_json_inject(
        cfg,
        &art.target_summary,
        PloidyJson {
            lam: lam_est,
            nrow,
            recalled: cnt(Verdict::Recalled),
            collapsed: cnt(Verdict::Collapsed),
            ambig: cnt(Verdict::Ambig),
            top2: Some((trow, tpair, ttie)),
        },
    )?;
    if cfg.ploidy_all {
        eprintln!(
            "[reseq2gene] → {} / {} / {} / {} / {}",
            tsv.display(),
            tsv2.display(),
            s1.display(),
            s2.display(),
            fa.display()
        );
    } else {
        eprintln!(
            "[reseq2gene] → {} / {} / {} / {}（全量等位序列未输出；--ploidy-all 才写）",
            tsv.display(),
            tsv2.display(),
            s1.display(),
            s2.display()
        );
    }
    let _ = nrec;
    Ok(())
}

fn write_target_artifacts(
    cfg: &Config,
    art: &Artifacts,
    res: &target::TargetResult,
    tp: &TargetParams,
    refs: &[target::RefRecord],
    unitigs: &[Unitig],
) -> Result<(), Box<dyn Error>> {
    // 各产物写不同文件、只读共享 res/refs/unitigs：并行走 rayon pool（--cpu
    // 有界），避免单线程顺序写 3GB 级产物（pan 每画布 20-37s）。
    let (tx, rx) = std::sync::mpsc::channel::<(usize, std::io::Result<()>)>();
    let (plain_results, ps_res, alt_res) = {
        let ps_holder: std::sync::Mutex<Option<std::io::Result<target::PseudoStats>>> =
            std::sync::Mutex::new(None);
        let alt_holder: std::sync::Mutex<Option<std::io::Result<target::PseudoStats>>> =
            std::sync::Mutex::new(None);
        let ps_ref = &ps_holder;
        let alt_ref = &alt_holder;
        rayon::scope(|s| {
            macro_rules! spawn_w {
                ($i:expr, $call:expr) => {{
                    let tx = tx.clone();
                    s.spawn(move |_| {
                        let r: std::io::Result<()> = $call;
                        let _ = tx.send(($i, r));
                    });
                }};
            }
            spawn_w!(0, target::write_region_fasta(&art.target_regions, res, refs));
            spawn_w!(1, target::write_gene_fasta(&art.target_genes, res, refs));
            spawn_w!(2, target::write_placements(&art.target_placements, res, refs));
            spawn_w!(
                3,
                target::write_purged_fasta(&art.target_purged, res, refs, unitigs)
            );
            spawn_w!(
                4,
                target::write_alleles_tsv(&art.target_alleles, res, refs, unitigs)
            );
            spawn_w!(5, target::write_het_tsv(&art.target_het, res, refs));
            spawn_w!(
                6,
                target::write_novel_fasta(&art.target_novel, res, refs, unitigs, cfg.pseudo_pad)
            );
            spawn_w!(
                7,
                target::write_novel_gff3(&art.target_novel_gff, res, refs, unitigs, cfg.pseudo_pad)
            );
            spawn_w!(
                8,
                target::write_novel_alt_fasta(
                    &art.target_novel_alt,
                    res,
                    refs,
                    unitigs,
                    cfg.pseudo_pad
                )
            );
            spawn_w!(
                9,
                target::write_novel_alt_gff3(
                    &art.target_novel_alt_gff,
                    res,
                    refs,
                    unitigs,
                    cfg.pseudo_pad
                )
            );
            spawn_w!(
                10,
                target::write_novel_alleles_tsv(&art.target_novel_alleles, res, unitigs)
            );
            spawn_w!(
                11,
                target::write_gene_manifest(&art.target_gene_manifest, res, refs)
            );
            spawn_w!(
                12,
                std::fs::write(&art.target_summary, target::summary_json(res, tp))
            );
            s.spawn(move |_| {
                let r = target::write_pseudo(
                    &art.target_pseudo,
                    &art.target_pseudo_gff,
                    res,
                    refs,
                    unitigs,
                    cfg.pseudo_mode,
                    cfg.pseudo_pad,
                );
                *ps_ref.lock().unwrap() = Some(r);
            });
            if cfg.alt_pseudo {
                s.spawn(move |_| {
                    let r = target::write_pseudo_alt(
                        &art.target_pseudo_alt,
                        &art.target_pseudo_alt_gff,
                        res,
                        refs,
                        unitigs,
                        cfg.pseudo_mode,
                        cfg.pseudo_pad,
                    );
                    *alt_ref.lock().unwrap() = Some(r);
                });
            }
        });
        let mut slots: Vec<Option<std::io::Result<()>>> = (0..13).map(|_| None).collect();
        for _ in 0..13 {
            let (i, r) = rx.recv()?;
            slots[i] = Some(r);
        }
        let plain: Vec<std::io::Result<()>> = slots
            .into_iter()
            .map(|x| x.expect("每个写出任务恰回传一次"))
            .collect();
        (
            plain,
            ps_holder.into_inner().unwrap(),
            alt_holder.into_inner().unwrap(),
        )
    };
    for r in plain_results {
        r?;
    }
    eprintln!(
        "[reseq2gene] 等位清理: groups={} purged={} contig(s)={} bp={} 候选杂合位点={}",
        res.stats.allele_groups,
        res.stats.purged_placements,
        res.stats.purged_contigs,
        res.stats.purged_bp,
        res.stats.het_sites
    );
    if res.stats.purge_aborted_regions > 0 {
        eprintln!(
            "[reseq2gene] purge 熔断: {} 个高拷贝 region 达 pair 预算({})，{} 条摆放全保（该段未做等位清理；关熔断 = --allele-pair-budget 0）",
            res.stats.purge_aborted_regions,
            tp.allele_pair_budget,
            res.stats.purge_aborted_placements
        );
    }
    if cfg.verbose {
        eprintln!(
            "[reseq2gene] 候选补充(内部): pe_link={} orf={} bp={} groups={} alt={} alt_bp={}",
            res.stats.novel_pe,
            res.stats.novel_orf,
            res.stats.novel_bp,
            res.stats.novel_groups,
            res.stats.novel_alt_contigs,
            res.stats.novel_alt_bp
        );
    }
    let ps = ps_res.expect("write_pseudo 任务必回传")?;
    eprintln!(
        "[reseq2gene] 伪染色体: records={} total={} bp contig特征={} 基因={} (full={} partial={} missing={})",
        ps.records,
        ps.total_bp,
        ps.contig_features,
        ps.genes,
        ps.genes_full,
        ps.genes_partial,
        ps.genes_missing
    );
    eprintln!("[reseq2gene] → {}", art.target_regions.display());
    eprintln!("[reseq2gene] → {}", art.target_genes.display());
    eprintln!("[reseq2gene] → {}", art.target_placements.display());
    eprintln!("[reseq2gene] → {}", art.target_purged.display());
    eprintln!("[reseq2gene] → {}", art.target_alleles.display());
    eprintln!("[reseq2gene] → {}", art.target_het.display());
    eprintln!("[reseq2gene] → {}", art.target_novel.display());
    eprintln!("[reseq2gene] → {}", art.target_novel_gff.display());
    eprintln!("[reseq2gene] → {}", art.target_novel_alt.display());
    eprintln!("[reseq2gene] → {}", art.target_novel_alt_gff.display());
    eprintln!("[reseq2gene] → {}", art.target_novel_alleles.display());
    eprintln!("[reseq2gene] → {}", art.target_gene_manifest.display());
    eprintln!("[reseq2gene] → {}", art.target_summary.display());
    eprintln!("[reseq2gene] → {}", art.target_pseudo.display());
    eprintln!("[reseq2gene] → {}", art.target_pseudo_gff.display());
    if cfg.alt_pseudo {
        let ps = alt_res.expect("alt-pseudo 任务必回传")?;
        eprintln!(
            "[reseq2gene] 第二套等位伪染色体: records={} total={} bp contig特征={}",
            ps.records, ps.total_bp, ps.contig_features
        );
        eprintln!("[reseq2gene] → {}", art.target_pseudo_alt.display());
        eprintln!("[reseq2gene] → {}", art.target_pseudo_alt_gff.display());
    }
    if cfg.polish_reads {
        if !cfg.species.is_empty() {
            return Err(
                "--polish-reads 仅支持单参考 assembly；pan 多画布请逐参考运行".into(),
            );
        }
        let threads = if cfg.polish_threads == 0 {
            cfg.cpu.max(1)
        } else {
            cfg.polish_threads.max(1)
        };
        let aligner = polish::PolishAligner::parse(&cfg.polish_aligner).ok_or_else(|| {
            format!(
                "--polish-aligner 取 minimap2|minibwa: {}",
                cfg.polish_aligner
            )
        })?;
        let pp = polish::PolishParams {
            aligner,
            minimap2_bin: cfg.minimap2_bin.clone(),
            minibwa_bin: cfg.minibwa_bin.clone(),
            samtools_bin: cfg.samtools_bin.clone(),
            threads,
            min_mq: cfg.polish_min_mq,
            min_depth: cfg.polish_min_depth,
            call_fract: cfg.polish_call_fract,
        };
        let work = PathBuf::from(format!("{}.polish_work", art.target_pseudo.display()));
        eprintln!(
            "[reseq2gene] read polishing: {} 比对 reads → samtools consensus (threads={}, minMQ={}, minDepth={}, callFract={})",
            aligner.as_str(),
            threads,
            pp.min_mq,
            pp.min_depth,
            pp.call_fract
        );
        let st = polish::polish_with_reads(
            &art.target_pseudo,
            &cfg.left,
            &cfg.right,
            &cfg.single,
            &art.target_predict,
            &work,
            &pp,
        )?;
        eprintln!(
            "[reseq2gene] read polishing: records={} (polished={} restored={}) bp {}→{} N {}→{}",
            st.input_records,
            st.polished_records,
            st.restored_records,
            st.input_bp,
            st.output_bp,
            st.input_n,
            st.output_n
        );
        eprintln!("[reseq2gene] → {}", art.target_predict.display());
    }
    Ok(())
}

/// assembly --species 驱动（pangenome）：Phase A 一次 → B 逐物种（种内 gang
/// 取自 pan-loci）→ C 跨物种共识堆回（dup_share=xspecies）→ D 逐物种产物切片
/// out.<sp>.target_* → 总表 out.pan_locus.tsv。重测序数据只有一份：组装/摆放
/// 共用，每个参考只是"另一套要映射的基因坐标"。
fn run_pan_assembly(
    cfg: &Config,
    unitigs: &[Unitig],
    scaf_links: &[ScaffoldLink],
    cached_reads: Option<&ReadCache>,
    coverage_peak: f64,
    graveyard: Option<Graveyard>,
    t: &mut Instant,
) -> Result<Option<reseq_graph::panassist::AssistSummary>, Box<dyn Error>> {
    use std::collections::HashMap;
    let names: Vec<String> = cfg.species.iter().map(|s| s.name.clone()).collect();
    let pan_dbg = std::env::var_os("RESEQ_DEBUG_TIMINGS").is_some();
    let pan_t0 = Instant::now();
    let mut pan_t = Instant::now();
    macro_rules! pan_mark {
        ($label:expr) => {
            if pan_dbg {
                eprintln!(
                    "[reseq2gene] pan计时: {}={:.1}s（累计 {:.1}s）",
                    $label,
                    pan_t.elapsed().as_secs_f64(),
                    pan_t0.elapsed().as_secs_f64()
                );
            }
            pan_t = Instant::now();
        };
    }
    let loci_path = cfg
        .pan_loci
        .as_deref()
        .expect("args 校验：多物种 --species 必带 --pan-loci");
    let loci = reseq_graph::panloci::read_loci(loci_path, &names)?;
    let multi = loci
        .iter()
        .filter(|l| {
            let mut sps: Vec<&str> = l.members.iter().map(|m| m.species.as_str()).collect();
            sps.sort_unstable();
            sps.dedup();
            sps.len() > 1
        })
        .count();
    eprintln!(
        "[reseq2gene] pangenome: {} 参考 ({}), pan-locus {} 个（跨物种 {}）",
        names.len(),
        names.join(", "),
        loci.len(),
        multi,
    );
    let xgroups = reseq_graph::panloci::group_for_backfill(&loci, &names);
    eprintln!(
        "[reseq2gene] xspecies: 候选跨物种 locus {} 个",
        xgroups.len()
    );
    // xspecies 逐外显子投影 + ORF 门：解析各物种注释块（每基因 exon/CDS）。
    let mut gene_parts: Vec<std::collections::HashMap<String, target::GeneParts>> =
        Vec::with_capacity(cfg.species.len());
    for sp in &cfg.species {
        let parts = target::parse_gene_parts(&sp.gff)?;
        if pan_dbg {
            eprintln!(
                "[reseq2gene] pan计时[{}]: 注释块 genes={} 有CDS={}",
                sp.name,
                parts.len(),
                parts.values().filter(|p| !p.cds.is_empty()).count()
            );
        }
        gene_parts.push(parts);
    }
    pan_mark!("gene_parts");
    // ---- B：逐画布顺序执行（任一时刻只驻留一个参考基因组）。
    // G4 --pan-prune：锚画布先行（拿逐位点覆盖证据）→ 其余画布按
    // pident≥τ 分箱后只真跑差异子集；不开裁剪时本循环退化为声明序全量
    // （与 G4 前逐字节）。----
    let anchor_i = if cfg.pan_prune {
        match &cfg.pan_anchor {
            Some(a) => names
                .iter()
                .position(|s| s == a)
                .expect("args 校验：--pan-anchor 须为声明物种"),
            None => 0,
        }
    } else {
        0
    };
    let orth_edges = match (&cfg.pan_orth, cfg.pan_prune) {
        (Some(p), true) => reseq_graph::panorth::read_orth(p, &names)?,
        _ => Vec::new(),
    };
    let mut plan: Option<reseq_graph::panloci::PrunePlan> = None;
    let mut targets_opt: Vec<Option<target::TargetResult>> =
        (0..cfg.species.len()).map(|_| None).collect();
    // --phase 的 gapfill/local-assembly 候选缓存（共识 pass 填，分相重抽取复用）。
    let mut fill_caches: Vec<Option<SpeciesFillCache>> =
        (0..cfg.species.len()).map(|_| None).collect();
    let mut tps_opt: Vec<Option<TargetParams>> = (0..cfg.species.len()).map(|_| None).collect();
    let mut local_evs: Vec<Option<reseq_graph::localasm::LocalAsmEvidence>> =
        (0..cfg.species.len()).map(|_| None).collect();
    let order: Vec<usize> = if cfg.pan_prune {
        let mut o = vec![anchor_i];
        o.extend((0..names.len()).filter(|&i| i != anchor_i));
        o
    } else {
        (0..names.len()).collect()
    };
    for &si in &order {
        let sp = &cfg.species[si];
        eprintln!("[reseq2gene] ── 物种 {} ──", sp.name);
        let tm_ref0 = Instant::now();
        let refs = target::read_reference(&sp.genome)?;
        if std::env::var("RESEQ_DEBUG_TIMINGS").is_ok() {
            eprintln!(
                "[reseq2gene] pan计时[{}]: 参考装载={:.1}s",
                sp.name,
                tm_ref0.elapsed().as_secs_f64()
            );
        }
        // pan 画布的种内 dup 分组默认与单参考同源：auto dupscan（后端由
        // --dup-backend 选，--no-dup-groups 关闭）。pan-loci 仍驱动 Phase C
        // xspecies 回填、pan 总表与 P1 expect_copies，但不用于画布内 gang
        // （pan-loci gang 与单参考 dupscan 的分组差异会影响结构投影）。逃生口
        // RESEQ_PAN_DUP_LOCI=1 回到旧行为（pan-loci 同物种成员 Inline gang）。
        let pan_dup_loci = std::env::var_os("RESEQ_PAN_DUP_LOCI").is_some();
        let groups = if cfg.no_dup_groups || !pan_dup_loci {
            Vec::new()
        } else {
            reseq_graph::panloci::dup_groups_for_species(&loci, &sp.name)
        };
        let grouping = if cfg.no_dup_groups {
            Grouping::None
        } else if pan_dup_loci {
            if groups.is_empty() {
                Grouping::None
            } else {
                Grouping::Inline(&groups)
            }
        } else {
            Grouping::Auto
        };
        // 空集=该画布无可裁对象：必须传 None，让钩子（CDS 过滤）整体不触发，
        // ON 轨上空裁剪画布与 OFF 轨严格同路径。
        let drop = plan
            .as_ref()
            .filter(|p| !p.per_species[si].is_empty())
            .map(|p| &p.per_species[si]);
        let (mut res, tp, local_ev) = if cfg.phase
            && std::env::var_os("RESEQ_PHASE_NO_FILL_CACHE").is_none()
            && (cfg.run_fill_gaps() || cfg.run_local_assemble())
            && (!cfg.left.is_empty() || !cfg.single.is_empty())
        {
            let mut fc = SpeciesFillCache::default();
            let out = run_target_phase(
                cfg,
                unitigs,
                scaf_links,
                cached_reads,
                coverage_peak,
                t,
                &refs,
                &sp.gff,
                grouping,
                Some(&sp.name),
                drop,
                if cfg.pan_graph_assist {
                    Some((&loci, &names))
                } else {
                    None
                },
                FillCacheMode::Populate(&mut fc),
            )?;
            fill_caches[si] = Some(fc);
            out
        } else {
            run_target_phase(
                cfg,
                unitigs,
                scaf_links,
                cached_reads,
                coverage_peak,
                t,
                &refs,
                &sp.gff,
                grouping,
                Some(&sp.name),
                drop,
                if cfg.pan_graph_assist {
                    Some((&loci, &names))
                } else {
                    None
                },
                FillCacheMode::Off,
            )?
        };
        if pan_dup_loci && !cfg.no_dup_groups {
            if let Some(ann) = res.dup.as_mut() {
                // merge 内部标号 g{id} 的 id 即 locus 数字号（构造保证）→ 改 L{id}，
                // manifest dup_group 列可溯源到 pan 总表（仅 Inline pan-loci gang）。
                for v in ann.gang_of_region.iter_mut() {
                    for lab in v.iter_mut() {
                        if let Some(n) = lab.strip_prefix('g').and_then(|x| x.parse::<usize>().ok())
                        {
                            *lab = format!("L{n}");
                        }
                    }
                }
            }
        }
        if cfg.pan_prune {
            if si == anchor_i {
                // 锚画布逐 locus 覆盖证据（成员体 covered 求和；分箱门 ④）
                let mut gidx: HashMap<&str, usize> = HashMap::new();
                for (ri, r) in res.regions.iter().enumerate() {
                    for g in &r.def.genes {
                        gidx.entry(g.name.as_str()).or_insert(ri);
                    }
                }
                let mut cov: HashMap<usize, u64> = HashMap::new();
                for l in &loci {
                    let mut sum = 0u64;
                    for m in &l.members {
                        if m.species == sp.name {
                            if let Some(&ri) = gidx.get(m.gene.as_str()) {
                                sum += target::dup_share_of(&res, ri, &m.gene).1;
                            }
                        }
                    }
                    cov.insert(l.id, sum);
                }
                let p = reseq_graph::panloci::compute_prune_plan(
                    &loci,
                    &orth_edges,
                    cfg.pan_prune_pident,
                    &names,
                    &sp.name,
                    &cov,
                );
                eprintln!(
                    "[reseq2gene] pan-prune: 锚={} τ={:.2} RBH 边={} → 可裁位点×画布={}",
                    sp.name,
                    cfg.pan_prune_pident,
                    orth_edges.len(),
                    p.total
                );
                plan = Some(p);
            } else {
                let p = plan.as_ref().expect("锚画布必先于其余画布");
                eprintln!(
                    "[reseq2gene] pan-prune: [{}] 裁剪基因={}（unevaluated；锚={}）",
                    sp.name,
                    p.per_species[si].len(),
                    names[anchor_i]
                );
            }
        }
        targets_opt[si] = Some(res);
        tps_opt[si] = Some(tp);
        local_evs[si] = local_ev;
        pan_mark!(format!("初始画布[{}]", sp.name));
    }
    let mut targets: Vec<target::TargetResult> = targets_opt
        .into_iter()
        .map(|x| x.expect("Phase B 每画布恰执行一次"))
        .collect();
    let mut tps: Vec<TargetParams> = tps_opt
        .into_iter()
        .map(|x| x.expect("Phase B 每画布恰执行一次"))
        .collect();
    // ---- C0：pan-graph-assist 延迟裁决（坟场 → 问题位点复活，只填 N）----
    // 放在 Phase C 之前：复活碱基可再被 xspecies 视作已有直接证据；manifest /
    // pseudo / placements 全在 Phase D 写时现算，天然自洽。assist 关闭时本块
    // 不执行、assist_ext 为空 → 后续 Phase C/D 与旧路径逐字节一致。
    let mut assist_ext: Vec<Unitig> = Vec::new();
    let mut assist_summary: Option<reseq_graph::panassist::AssistSummary> = None;
    if cfg.pan_graph_assist {
        use reseq_graph::panassist::{self, AssistParams, GraveRow, Verdict};
        let min_len = cfg.pan_graph_assist_min_len;
        let entries: Vec<reseq_graph::cleanup::GraveEntry> =
            graveyard.map(|g| g.entries).unwrap_or_default();
        let verdicts = panassist::readmit_verdict(&entries, &AssistParams { min_len });
        // 扩展 contig 表：原 contig 序 + 账本序（ledger i → contig = unitigs.len() + i）
        assist_ext.reserve(unitigs.len() + entries.len());
        assist_ext.extend_from_slice(unitigs);
        assist_ext.extend(entries.iter().map(|e| e.unitig.clone()));
        let mut sum = panassist::AssistSummary {
            graveyard: entries.len(),
            rejects_short: verdicts
                .iter()
                .filter(|v| **v == Verdict::RejectShort)
                .count(),
            candidates: verdicts
                .iter()
                .filter(|v| **v == Verdict::Candidate)
                .count(),
            ..Default::default()
        };
        let cand_items: Vec<target::RescueItem> = verdicts
            .iter()
            .enumerate()
            .filter(|(_, v)| **v == Verdict::Candidate)
            .map(|(i, _)| target::RescueItem {
                ledger_idx: i,
                contig: unitigs.len() + i,
            })
            .collect();
        let mut readmit_rows: Vec<GraveRow> = Vec::new();
        let mut anchored_any = vec![false; entries.len()];
        for (si, sp) in cfg.species.iter().enumerate() {
            let refs = target::read_reference(&sp.genome)?;
            // 每 region 逐基因覆盖（与 target::write_gene_manifest 同口径）
            let regions_cover: Vec<Vec<panassist::GeneCover>> = targets[si]
                .regions
                .iter()
                .map(|r| {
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
                            (g.name.clone(), cov, (b - a).max(1) as u64)
                        })
                        .collect()
                })
                .collect();
            let probs = panassist::problem_regions(&loci, &names, &sp.name, &regions_cover);
            let prob_regions: Vec<usize> = probs.iter().map(|p| p.region).collect();
            let merge = target::panassist_merge(
                &mut targets[si],
                &refs,
                &prob_regions,
                &cand_items,
                &assist_ext,
                &tps[si],
            );
            targets[si].stats.pan_problem_regions = probs.len();
            let mut hits = merge.hits.clone();
            hits.sort_by_key(|h| (h.region, h.ledger_idx));
            for h in &hits {
                anchored_any[h.ledger_idx] = true;
                let p = &probs[prob_regions.binary_search(&h.region).unwrap()];
                let locus = if p.loci.is_empty() {
                    "-".to_string()
                } else {
                    p.loci
                        .iter()
                        .map(|id| format!("L{id}"))
                        .collect::<Vec<_>>()
                        .join(",")
                };
                let e = &entries[h.ledger_idx];
                readmit_rows.push(GraveRow {
                    ledger_idx: h.ledger_idx,
                    reason: e.reason.as_str(),
                    len: e.unitig.seq.len(),
                    cov_mean: e.unitig.cov_mean,
                    species: sp.name.clone(),
                    region: Some(h.region),
                    locus,
                    verdict: "readmitted",
                    basis: format!("{}:{}", p.scope, h.status_before),
                });
            }
            let sa = panassist::SpeciesAssist {
                species: sp.name.clone(),
                problem_regions: probs.len(),
                anchored: merge.anchored,
                readmitted: hits.len(),
                painted_bp: merge.painted_bp,
            };
            sum.anchored += sa.anchored;
            sum.readmitted += sa.readmitted;
            sum.painted_bp += sa.painted_bp;
            eprintln!(
                "[reseq2gene] pan-graph-assist {}",
                panassist::species_banner(&sa)
            );
            sum.per_species.push(sa);
        }
        // 未在任何画布复活的条目：短拒 / 候选未锚定（按账本序，排在复活行后）
        let mut rows_tail: Vec<GraveRow> = Vec::new();
        for (i, e) in entries.iter().enumerate() {
            match verdicts[i] {
                Verdict::RejectShort => rows_tail.push(GraveRow {
                    ledger_idx: i,
                    reason: e.reason.as_str(),
                    len: e.unitig.seq.len(),
                    cov_mean: e.unitig.cov_mean,
                    species: "-".into(),
                    region: None,
                    locus: "-".into(),
                    verdict: "reject_short",
                    basis: format!("len<{min_len}"),
                }),
                Verdict::Candidate => {
                    if !anchored_any[i] {
                        rows_tail.push(GraveRow {
                            ledger_idx: i,
                            reason: e.reason.as_str(),
                            len: e.unitig.seq.len(),
                            cov_mean: e.unitig.cov_mean,
                            species: "-".into(),
                            region: None,
                            locus: "-".into(),
                            verdict: "candidate",
                            basis: "unanchored".into(),
                        });
                    }
                }
            }
        }
        let mut rows = readmit_rows;
        rows.extend(rows_tail);
        let gy_path =
            std::path::PathBuf::from(format!("{}.pan_graveyard.tsv", cfg.output.display()));
        panassist::write_graveyard_tsv(&gy_path, &rows)?;
        eprintln!("[reseq2gene] pan-graph-assist: {}", sum.totals());
        eprintln!("[reseq2gene] → {}", gy_path.display());
        assist_summary = Some(sum);
        pan_mark!("pan-assist");
    }
    // Phase D 写产物用的 contig 表：assist ON 时带扩展段（PanRescue 摆放的
    // contig 下标落在 unitigs.len()..）；否则就是原表。
    let all_unitigs: &[Unitig] = if cfg.pan_graph_assist {
        &assist_ext
    } else {
        unitigs
    };
    // ---- C：跨物种共识堆回（只填 N；借碱基带物种间分歧，xspecies 显式标注）----
    let xsts = target::xspecies_backfill_with_parts(&mut targets, &xgroups, &gene_parts);
    pan_mark!("xspecies");
    if xsts.iter().any(|st| st.genes_filled > 0) {
        log_stage(t, "xspecies");
    }
    for (sp, st) in names.iter().zip(&xsts) {
        if st.genes_filled > 0 {
            eprintln!(
                "[reseq2gene] [{sp}] 跨物种堆回: 借基因={} 填补={} bp regions={}（只填 N，manifest dup_share=xspecies）",
                st.genes_filled, st.filled_bp, st.regions_touched
            );
        }
    }
    // ---- D：逐物种产物切片（参考重载入，内存仍是一时刻一个基因组）----
    let mut gene_ri: Vec<HashMap<String, usize>> = Vec::with_capacity(targets.len());
    for tg in &targets {
        let mut m: HashMap<String, usize> = HashMap::new();
        for (ri, r) in tg.regions.iter().enumerate() {
            for g in &r.def.genes {
                m.entry(g.name.clone()).or_insert(ri);
            }
        }
        gene_ri.push(m);
    }
    for (si, sp) in cfg.species.iter().enumerate() {
        let refs = target::read_reference(&sp.genome)?;
        let stem = std::path::PathBuf::from(format!("{}.{}", cfg.output.display(), sp.name));
        let art_sp = artifact_paths(&stem)?;
        write_target_artifacts(cfg, &art_sp, &targets[si], &tps[si], &refs, all_unitigs)?;
        pan_mark!(format!("产物切片[{}]", sp.name));
    }
    let pan_path = std::path::PathBuf::from(format!("{}.pan_locus.tsv", cfg.output.display()));
    reseq_graph::panloci::write_pan_locus_tsv(&pan_path, &names, &loci, &|si, m| {
        // G4：被裁成员如实 pruned（未评估 ≠ absent ≠ missing 零摆放）
        if plan
            .as_ref()
            .is_some_and(|p| p.per_species[si].contains(&m.gene))
        {
            return ("pruned".to_string(), 0, None);
        }
        match gene_ri.get(si).and_then(|mm| mm.get(&m.gene)) {
            Some(&ri) => target::dup_share_of(&targets[si], ri, &m.gene),
            None => ("absent".to_string(), 0, None),
        }
    })?;
    pan_mark!("pan_locus");
    eprintln!("[reseq2gene] → {}", pan_path.display());
    // 非多倍体 pan：输出 pan-locus 代表序列（每个 pan-locus 一条；覆盖比例最高，
    // 平手锚画布优先；序列已含 dup 堆回与 xspecies 回填；坐标=所选成员基因体）。
    if cfg.ploidy == 0 {
        let pan_fa = std::path::PathBuf::from(format!("{}.pan_pseudo.fa", cfg.output.display()));
        let pan_tsv = std::path::PathBuf::from(format!("{}.pan_pseudo.tsv", cfg.output.display()));
        let (nrec, nloci) = reseq_graph::panloci::write_pan_pseudo(
            &pan_fa,
            &pan_tsv,
            &names,
            &targets,
            &loci,
            cfg.pan_anchor.as_deref(),
        )?;
        pan_mark!("pan_pseudo");
        eprintln!(
            "[reseq2gene] pan_pseudo: {}/{} 个 pan-locus 代表序列（覆盖比例最高；平手锚画布优先）→ {} / {}",
            nrec,
            nloci,
            pan_fa.display(),
            pan_tsv.display()
        );
    }
    // ---- G-pan：pan 跨画布联合多倍体召回（--ploidy-pan，opt-in）----
    // contig 按跨画布 anchors 唯一 owner 到画布（严格最大才归属，并列=共享不归属）去重；
    // 各画布只保留 owner 证据、按跨画布汇总 λ̂ 抽取等位簇；同一 pan-locus 下
    // 各画布簇合并后统一执行剂量/四律并标注画布+基因来源。
    if cfg.ploidy > 0 && cfg.ploidy_pan {
        use reseq_graph::panploidy;
        use reseq_graph::ploidy::{self, PloidyParams, Verdict};
        let per_sp = targets
            .iter()
            .map(reseq_graph::phase::score_all_placements)
            .collect::<Vec<_>>();
        let (owners, owner_counts) = panploidy::canvas_owners(&per_sp, unitigs.len());
        pan_mark!("ploidy-pan:owners");
        let p_pan = PloidyParams {
            ploidy: cfg.ploidy,
            min_dosage: cfg.ploidy_min_dosage,
            body_shrink: 0,
            short_overlap_bp: 30,
            short_gene_max_bp: 500,
            ref_allele: false,
            read_ref: false,
            ..PloidyParams::default()
        };
        // pass-1：逐画布 owner 过滤后的基因原始列均深 → 跨画布汇总 λ̂。
        let mut depth_maps: Vec<HashMap<String, f64>> = Vec::with_capacity(targets.len());
        for (si, tg) in targets.iter().enumerate() {
            let (genes, depths) =
                ploidy::gene_depths_pan(&tg.regions, &tg.purge, unitigs, &p_pan, si, &owners);
            let mut m: HashMap<String, f64> = HashMap::with_capacity(genes.len());
            for (g, d) in genes.iter().zip(depths.iter()) {
                *m.entry(g.gene.clone()).or_insert(0.0) += *d;
            }
            depth_maps.push(m);
        }
        pan_mark!("ploidy-pan:pass1");
        let (pan_lam, nz_loci) =
            panploidy::estimate_pan_lambda(&loci, &names, &depth_maps, cfg.ploidy, coverage_peak);
        pan_mark!("ploidy-pan:lambda");
        // pass-2：逐画布按 pan λ 抽取等位簇（含同源池参考样簇），再跨画布合并裁决。
        let mut recalls_by_canvas: Vec<HashMap<String, ploidy::LocusRecall>> =
            Vec::with_capacity(targets.len());
        for (si, sp) in cfg.species.iter().enumerate() {
            let refs = target::read_reference(&sp.genome)?;
            let refwin_gene = |seqid_idx: usize, s: i64, e: i64| -> Option<Vec<u8>> {
                let rec = refs.get(seqid_idx)?;
                if s < 0 || e <= s || e as usize > rec.seq.len() {
                    return None;
                }
                Some(rec.seq[s as usize..e as usize].to_ascii_uppercase())
            };
            let (genes, recalls) = ploidy::recall_gene_parts_pan(
                &targets[si].regions,
                &targets[si].purge,
                unitigs,
                &p_pan,
                pan_lam,
                refwin_gene,
                targets[si].dup.as_ref(),
                si,
                &owners,
            );
            let mut m: HashMap<String, ploidy::LocusRecall> = HashMap::with_capacity(genes.len());
            for (g, r) in genes.iter().zip(recalls) {
                m.insert(g.gene.clone(), r);
            }
            recalls_by_canvas.push(m);
            pan_mark!(format!("ploidy-pan:pass2[{}]", sp.name));
        }
        let (calls, pstats) = panploidy::build_pan_calls(
            &loci,
            &names,
            &recalls_by_canvas,
            &p_pan,
            &depth_maps,
            pan_lam,
        );
        pan_mark!("ploidy-pan:calls");
        let tsv = std::path::PathBuf::from(format!("{}.pan_ploidy.tsv", cfg.output.display()));
        let fa =
            std::path::PathBuf::from(format!("{}.pan_ploidy_alleles.fa", cfg.output.display()));
        panploidy::write_pan_ploidy_tsv(&tsv, &calls, cfg.ploidy, cfg.ploidy_min_dosage, &pstats)?;
        let nfa = panploidy::write_pan_ploidy_alleles_fa(&fa, &calls)?;
        pan_mark!("ploidy-pan:write");
        let cnt = |v: Verdict| calls.iter().filter(|c| c.verdict == v).count();
        eprintln!(
            "[reseq2gene] ploidy-pan: P={} λ̂={:.2}（跨画布汇总非零位点 {}）｜eligible pan-locus {}（多成员跳过 {}）｜recalled {} collapsed {} single {} lowdepth {} absence {} ambig {}",
            cfg.ploidy,
            pan_lam,
            nz_loci,
            pstats.eligible,
            pstats.multi_member,
            cnt(Verdict::Recalled),
            cnt(Verdict::Collapsed),
            cnt(Verdict::Single),
            cnt(Verdict::LowDepth),
            cnt(Verdict::Absence),
            cnt(Verdict::Ambig),
        );
        let oc = owner_counts
            .iter()
            .zip(names.iter())
            .map(|(n, s)| format!("{s}={n}"))
            .collect::<Vec<_>>()
            .join(" ");
        eprintln!(
            "[reseq2gene] ploidy-pan: contig owner 去重 [{oc}]；recalled 等位序列 {} 条 → {} / {}",
            nfa,
            tsv.display(),
            fa.display()
        );
    } else if cfg.ploidy > 0 && !cfg.ploidy_regions {
        use reseq_graph::ploidy::{self, Verdict};
        type GeneStore = (
            String,
            Vec<String>,
            Vec<ploidy::GeneLocusMeta>,
            Vec<ploidy::LocusRecall>,
            f64,
        );
        let mut store: Vec<GeneStore> = Vec::new();
        for (si, sp) in cfg.species.iter().enumerate() {
            let refs = target::read_reference(&sp.genome)?;
            let (pp, names, genes, recalls, lam) = ploidy_recall_genes_canvas(
                cfg,
                &targets[si],
                &refs,
                unitigs,
                local_evs[si].as_ref(),
                coverage_peak,
            );
            let stem = std::path::PathBuf::from(format!("{}.{}", cfg.output.display(), sp.name));
            let art_sp = artifact_paths(&stem)?;
            let tsv = std::path::PathBuf::from(format!("{}.ploidy.tsv", stem.display()));
            let (nrow, _) = ploidy::write_ploidy_tsv_genes(&tsv, &names, &genes, &recalls, &pp)?;
            let cnt = |v: Verdict| recalls.iter().filter(|r| r.verdict == v).count();
            eprintln!(
                "[reseq2gene] ploidy[{}]: P={} λ̂={:.1}｜recalled {} collapsed {} single {} lowdepth {} absence {} ambig {}（表 {} 行）",
                sp.name,
                cfg.ploidy,
                lam,
                cnt(Verdict::Recalled),
                cnt(Verdict::Collapsed),
                cnt(Verdict::Single),
                cnt(Verdict::LowDepth),
                cnt(Verdict::Absence),
                cnt(Verdict::Ambig),
                nrow,
            );
            eprintln!(
                "[reseq2gene] ploidy[{}]: 判定单位=单个基因——{} 个基因（每个基因一个 locus）",
                sp.name,
                recalls.len()
            );
            ploidy_json_inject(
                cfg,
                &art_sp.target_summary,
                PloidyJson {
                    lam,
                    nrow,
                    recalled: cnt(Verdict::Recalled),
                    collapsed: cnt(Verdict::Collapsed),
                    ambig: cnt(Verdict::Ambig),
                    top2: None,
                },
            )?;
            store.push((sp.name.clone(), names, genes, recalls, lam));
        }
        let fa = std::path::PathBuf::from(format!("{}.ploidy_alleles.fa", cfg.output.display()));
        let cvs: Vec<ploidy::GenePloidyCanvas<'_>> = store
            .iter()
            .map(|(sp, names, genes, recalls, _)| {
                (
                    sp.as_str(),
                    names.as_slice(),
                    genes.as_slice(),
                    recalls.as_slice(),
                )
            })
            .collect();
        if cfg.ploidy_all {
            let nfa = ploidy::write_ploidy_alleles_multi_genes(&fa, &cvs)?;
            eprintln!(
                "[reseq2gene] ploidy: 全画布全量等位序列 {} 条 → {}",
                nfa,
                fa.display()
            );
        }
        let tsv2 = std::path::PathBuf::from(format!("{}.ploidy_top2.tsv", cfg.output.display()));
        let s1 = std::path::PathBuf::from(format!("{}.sub1.fa", cfg.output.display()));
        let s2 = std::path::PathBuf::from(format!("{}.sub2.fa", cfg.output.display()));
        let (trow, tpair, ttie) = ploidy::write_ploidy_top2_multi_genes(&tsv2, &s1, &s2, &cvs)?;
        eprintln!(
            "[reseq2gene] ploidy-top2: 全画布代表视图 {} 个位点（成对 {}，其中 sub_tie {}）→ {}；sub1.fa {} 条 / sub2.fa {} 条（每对一条进 sub1、一条进 sub2；collapsed/single 只出一条、lowdepth/absence/ambig 不进表）",
            trow,
            tpair,
            ttie,
            tsv2.display(),
            tpair,
            tpair
        );
        eprintln!(
            "[reseq2gene] ploidy-top2: sub1=近参考侧、sub2=远侧——按位点局部标签、非全基因组分相亚基因组；准确归属请用 sub1/sub2 建多物种单基因树"
        );
    } else if cfg.ploidy > 0 {
        use reseq_graph::ploidy::{self, Verdict};
        let mut store: Vec<(String, Vec<String>, Vec<ploidy::LocusRecall>, f64)> = Vec::new();
        for (si, sp) in cfg.species.iter().enumerate() {
            let refs = target::read_reference(&sp.genome)?;
            let (pp, names, recalls, lam) =
                ploidy_recall_canvas(cfg, &targets[si], &refs, unitigs, coverage_peak);
            let stem = std::path::PathBuf::from(format!("{}.{}", cfg.output.display(), sp.name));
            let art_sp = artifact_paths(&stem)?;
            let tsv = std::path::PathBuf::from(format!("{}.ploidy.tsv", stem.display()));
            let (nrow, _) =
                ploidy::write_ploidy_tsv(&tsv, &names, &targets[si].regions, &recalls, &pp)?;
            let cnt = |v: Verdict| recalls.iter().filter(|r| r.verdict == v).count();
            let ngenes: usize = targets[si].regions.iter().map(|r| r.def.genes.len()).sum();
            let rmin = targets[si]
                .regions
                .iter()
                .map(|r| r.def.genes.len())
                .min()
                .unwrap_or(0);
            let rmax = targets[si]
                .regions
                .iter()
                .map(|r| r.def.genes.len())
                .max()
                .unwrap_or(0);
            eprintln!(
                "[reseq2gene] ploidy[{}]: P={} λ̂={:.1}｜recalled {} collapsed {} single {} lowdepth {} absence {} ambig {}（表 {} 行）",
                sp.name,
                cfg.ploidy,
                lam,
                cnt(Verdict::Recalled),
                cnt(Verdict::Collapsed),
                cnt(Verdict::Single),
                cnt(Verdict::LowDepth),
                cnt(Verdict::Absence),
                cnt(Verdict::Ambig),
                nrow,
            );
            eprintln!(
                "[reseq2gene] ploidy[{}]: 判定单位=参考区域——{} 个基因合并为 {} 个区域（每区 {}–{} 个）",
                sp.name,
                ngenes,
                targets[si].regions.len(),
                rmin,
                rmax
            );
            // pan 的 top2 是全画布合并产物，不进逐画布 JSON（banner 报数）。
            ploidy_json_inject(
                cfg,
                &art_sp.target_summary,
                PloidyJson {
                    lam,
                    nrow,
                    recalled: cnt(Verdict::Recalled),
                    collapsed: cnt(Verdict::Collapsed),
                    ambig: cnt(Verdict::Ambig),
                    top2: None,
                },
            )?;
            store.push((sp.name.clone(), names, recalls, lam));
        }
        let fa = std::path::PathBuf::from(format!("{}.ploidy_alleles.fa", cfg.output.display()));
        let cvs: Vec<ploidy::PloidyCanvas<'_>> = store
            .iter()
            .zip(targets.iter())
            .map(|((sp, names, recalls, _), tg)| {
                (
                    sp.as_str(),
                    names.as_slice(),
                    tg.regions.as_slice(),
                    recalls.as_slice(),
                )
            })
            .collect();
        if cfg.ploidy_all {
            let nfa = ploidy::write_ploidy_alleles_multi(&fa, &cvs)?;
            eprintln!(
                "[reseq2gene] ploidy: 全画布全量等位序列 {} 条 → {}",
                nfa,
                fa.display()
            );
        }
        let tsv2 = std::path::PathBuf::from(format!("{}.ploidy_top2.tsv", cfg.output.display()));
        let s1 = std::path::PathBuf::from(format!("{}.sub1.fa", cfg.output.display()));
        let s2 = std::path::PathBuf::from(format!("{}.sub2.fa", cfg.output.display()));
        let (trow, tpair, ttie) = ploidy::write_ploidy_top2_multi(&tsv2, &s1, &s2, &cvs)?;
        eprintln!(
            "[reseq2gene] ploidy-top2: 全画布代表视图 {} 个位点（成对 {}，其中 sub_tie {}）→ {}；sub1.fa {} 条 / sub2.fa {} 条（每对一条进 sub1、一条进 sub2；collapsed/single 只出一条、lowdepth/absence/ambig 不进表）",
            trow,
            tpair,
            ttie,
            tsv2.display(),
            tpair,
            tpair
        );
        eprintln!(
            "[reseq2gene] ploidy-top2: sub1=近参考侧、sub2=远侧——按位点局部标签、非全基因组分相亚基因组；准确归属请用 sub1/sub2 建多物种单基因树"
        );
    }
    // ---- P：F1 亚基因组分相：互斥归属 → 过滤重抽取 → 纯净切片（禁借用）----
    // gapfill/local-asm 碱基不进 placement，所以 purity 必须整条抽取链重走，
    // 不能事后重画；ram 读段缓存让第二遍只贵一个抽取。
    if cfg.phase {
        use reseq_graph::phase::{self, PhaseAssign};
        let per_sp: Vec<_> = targets.iter().map(phase::score_placements).collect();
        let lin_idx: Vec<(String, Vec<usize>)> = cfg
            .phase_lineages
            .iter()
            .map(|(ln, members)| {
                (
                    ln.clone(),
                    members
                        .iter()
                        .filter_map(|m| names.iter().position(|n| n == m))
                        .collect(),
                )
            })
            .collect();
        let assigns = if lin_idx.is_empty() {
            phase::classify(&per_sp, unitigs.len(), cfg.phase_margin)
        } else {
            phase::classify_with_lineages(&per_sp, unitigs.len(), cfg.phase_margin, &lin_idx)
        };
        pan_mark!("phase:score+classify");
        let c = phase::count(&assigns);
        let mut owners = vec![0usize; names.len()];
        for a in &assigns {
            if let PhaseAssign::Owner(si) = a {
                owners[*si] += 1;
            }
        }
        eprintln!(
            "[reseq2gene] phase: margin={} 归属 {}（共 {}）｜ambig {}（tie {} / <margin {}）｜unplaced {}",
            cfg.phase_margin,
            owners.iter().zip(&names).map(|(n, s)| format!("{s}={n}")).collect::<Vec<_>>().join(" "),
            c.owner,
            c.ambig_tie + c.ambig_margin,
            c.ambig_tie,
            c.ambig_margin,
            c.unplaced,
        );
        // pan 视图已落盘，共识 targets 让位给分相 targets（同刻仍是一参考一画布）
        drop(std::mem::take(&mut targets));
        drop(std::mem::take(&mut tps));
        let mut ptargets: Vec<target::TargetResult> = Vec::with_capacity(cfg.species.len());
        for (si, sp) in cfg.species.iter().enumerate() {
            // 归属本物种的 contig + 全部未摆放（零归属证据 = 零污染风险，且
            // 竞争格局变干净后可能落位 = 回收覆盖）
            let keeps: Vec<usize> = (0..unitigs.len())
                .filter(|ci| {
                    assigns[*ci] == PhaseAssign::Unplaced
                        || matches!(assigns[*ci], PhaseAssign::Owner(s) if s == si)
                })
                .collect();
            let mut new_idx = vec![usize::MAX; unitigs.len()];
            for (ni, &oi) in keeps.iter().enumerate() {
                new_idx[oi] = ni;
            }
            let f_unitigs: Vec<Unitig> = keeps.iter().map(|&ci| unitigs[ci].clone()).collect();
            let f_links: Vec<ScaffoldLink> = scaf_links
                .iter()
                .filter(|l| new_idx[l.c1] != usize::MAX && new_idx[l.c2] != usize::MAX)
                .map(|l| ScaffoldLink {
                    c1: new_idx[l.c1],
                    flip1: l.flip1,
                    c2: new_idx[l.c2],
                    flip2: l.flip2,
                    gap: l.gap,
                    support: l.support,
                })
                .collect();
            eprintln!(
                "[reseq2gene] ── 分相 {}（contig {}/{}）──",
                sp.name,
                f_unitigs.len(),
                unitigs.len()
            );
            let refs = target::read_reference(&sp.genome)?;
            // 分相画布内 dup 分组与共识/单参考同源：默认 auto dupscan；
            // RESEQ_PAN_DUP_LOCI=1 可回到旧 pan-loci 同物种 Inline gang。
            let pan_dup_loci = std::env::var_os("RESEQ_PAN_DUP_LOCI").is_some();
            let groups = if cfg.no_dup_groups || !pan_dup_loci {
                Vec::new()
            } else {
                reseq_graph::panloci::dup_groups_for_species(&loci, &sp.name)
            };
            let grouping = if cfg.no_dup_groups {
                Grouping::None
            } else if pan_dup_loci {
                if groups.is_empty() {
                    Grouping::None
                } else {
                    Grouping::Inline(&groups)
                }
            } else {
                Grouping::Auto
            };
            let (mut res, tp, _local_ev) = run_target_phase(
                cfg,
                &f_unitigs,
                &f_links,
                cached_reads,
                coverage_peak,
                t,
                &refs,
                &sp.gff,
                grouping,
                Some(&sp.name),
                // phase 分相重提取永远全量（与 --pan-prune 组合已在 CLI 互斥）
                None,
                // --pan-graph-assist 与 --phase 互斥（args 校验）
                None,
                FillCacheMode::Reuse(fill_caches[si].as_ref()),
            )?;
            if pan_dup_loci && !cfg.no_dup_groups {
                if let Some(ann) = res.dup.as_mut() {
                    for v in ann.gang_of_region.iter_mut() {
                        for lab in v.iter_mut() {
                            if let Some(n) =
                                lab.strip_prefix('g').and_then(|x| x.parse::<usize>().ok())
                            {
                                *lab = format!("L{n}");
                            }
                        }
                    }
                }
            }
            let stem =
                std::path::PathBuf::from(format!("{}.{}.phase", cfg.output.display(), sp.name));
            let art_ph = artifact_paths(&stem)?;
            write_target_artifacts(cfg, &art_ph, &res, &tp, &refs, &f_unitigs)?;
            pan_mark!(format!("phase:重抽取[{}]", sp.name));
            ptargets.push(res);
        }
        let mut pgene_ri: Vec<HashMap<String, usize>> = Vec::with_capacity(ptargets.len());
        for tg in &ptargets {
            let mut m: HashMap<String, usize> = HashMap::new();
            for (ri, r) in tg.regions.iter().enumerate() {
                for g in &r.def.genes {
                    m.entry(g.name.clone()).or_insert(ri);
                }
            }
            pgene_ri.push(m);
        }
        let phase_locus =
            std::path::PathBuf::from(format!("{}.phase_locus.tsv", cfg.output.display()));
        let (ok_n, total) = phase::write_phase_locus_tsv(
            &phase_locus,
            &names,
            &loci,
            &|si, m| match pgene_ri.get(si).and_then(|mm| mm.get(&m.gene)) {
                Some(&ri) => target::dup_share_of(&ptargets[si], ri, &m.gene),
                None => ("absent".to_string(), 0, None),
            },
            &lin_idx,
        )?;
        if !lin_idx.is_empty() && total > 0 {
            eprintln!(
                "[reseq2gene] phase QC: lineage 恰中 1 系 {} / {}（{:.1}%）",
                ok_n,
                total,
                100.0 * ok_n as f64 / total as f64
            );
        }
        let phase_tsv = std::path::PathBuf::from(format!("{}.phase.tsv", cfg.output.display()));
        phase::write_phase_tsv(&phase_tsv, &names, &per_sp, &assigns, cfg.phase_margin)?;
        pan_mark!("phase:输出");
        eprintln!(
            "[reseq2gene] → {} / {}",
            phase_tsv.display(),
            phase_locus.display()
        );
    }
    let _ = pan_t;
    if pan_dbg {
        eprintln!(
            "[reseq2gene] pan总计时: {:.1}s",
            pan_t0.elapsed().as_secs_f64()
        );
    }
    Ok(assist_summary)
}

fn run_assembly(cfg: Config) -> Result<(), Box<dyn Error>> {
    let mut cfg = cfg;
    normalize_output(&mut cfg.output)?;
    // 让 rayon 驱动的阶段（unitig / scaffold / target）也遵守 --cpu。
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.cpu.max(1))
        .build_global();
    let t_all = Instant::now();
    let mut t = Instant::now();

    eprintln!(
        "[reseq2gene] v{} k={} cpu={} seq_type={:?} min_cov={:?} cleanup={}",
        env!("CARGO_PKG_VERSION"),
        cfg.k,
        cfg.cpu,
        cfg.seq_type,
        cfg.min_cov,
        !cfg.no_cleanup
    );

    // G3：拼接收纳默认开启（miniprot 为环境必装件）——预检必须在任何重活之前
    // 炸（默认路径不许让用户跑完 40 分钟组装才告知引擎缺失；硬报错不降级）。
    if !cfg.no_spliced && (cfg.gff.is_some() || !cfg.species.is_empty() || cfg.pan_loci.is_some()) {
        spliced::resolve_miniprot(&cfg.miniprot_bin)?;
    }
    // --polish-reads 的外部可选依赖（minimap2/samtools consensus）同样在重活
    // 之前预检，缺工具立即报错，避免跑完组装才失败。
    if cfg.polish_reads {
        let aligner = polish::PolishAligner::parse(&cfg.polish_aligner).ok_or_else(|| {
            format!(
                "--polish-aligner 取 minimap2|minibwa: {}",
                cfg.polish_aligner
            )
        })?;
        polish::check_tools(
            aligner,
            &cfg.minimap2_bin,
            &cfg.minibwa_bin,
            &cfg.samtools_bin,
        )?;
    }

    // ---- 1-6. 计数 → unitig → 清理 → scaffolding（或 --contigs 直接载入） ----
    let art = artifact_paths(&cfg.output)?;
    let Assembly {
        unitigs,
        hs,
        min_cov,
        coverage_peak,
        scaf_stats,
        scaf_lens,
        scaf_links,
        reads: cached_reads,
        graveyard,
    } = assemble(&cfg, &art, &mut t)?;

    // 先落 contigs：即使后续基因区提取耗时很长或失败，组装结果也不会丢。
    output::write_fasta(&art.fasta, &unitigs)?;

    // ---- 7. 参考引导的基因区提取 ----
    // ---- 7. 参考引导的基因区提取 ----
    let mut pan_assist_summary: Option<reseq_graph::panassist::AssistSummary> = None;
    if !cfg.species.is_empty() {
        pan_assist_summary = run_pan_assembly(
            &cfg,
            &unitigs,
            &scaf_links,
            cached_reads.as_ref(),
            coverage_peak,
            graveyard,
            &mut t,
        )?;
    } else if let (Some(ref_path), Some(gff_path)) = (&cfg.reference, &cfg.gff) {
        let refs = target::read_reference(ref_path)?;
        let grouping = match &cfg.dup_groups {
            Some(p) => Grouping::File(p.as_path()),
            None if cfg.no_dup_groups => Grouping::Off,
            None => Grouping::Auto,
        };
        let (res, tp, local_ev) = run_target_phase(
            &cfg,
            &unitigs,
            &scaf_links,
            cached_reads.as_ref(),
            coverage_peak,
            &mut t,
            &refs,
            gff_path,
            grouping,
            None,
            // 单参考路径永远全量（--pan-prune 只在多画布生效）
            None,
            // 单参考无 pan（--pan-graph-assist 需 ≥2 画布）
            None,
            FillCacheMode::Off,
        )?;
        write_target_artifacts(&cfg, &art, &res, &tp, &refs, &unitigs)?;
        if cfg.ploidy > 0 {
            run_ploidy_single(
                &cfg,
                &art,
                &res,
                &refs,
                &unitigs,
                local_ev.as_ref(),
                coverage_peak,
            )?;
        }
    }

    // ---- 8. 输出 ----
    if cfg.gfa {
        output::write_gfa(&art.gfa, &unitigs, cfg.k)?;
    }
    let mut st = stats::compute(&unitigs, cfg.k);
    if let Some(hs) = &hs {
        st.solid_kmers = hs.solid_kmers;
        st.genome_size_est = hs.genome_size;
        st.coverage_peak = if cfg.coverage_peak.is_some() {
            // 仅显式 override 时记录实际生效值；默认路径保持 histogram λ 逐字节不变。
            coverage_peak.round() as u64
        } else {
            hs.lambda
        };
        st.min_cov_used = min_cov as u64;
    }
    if let Some(s) = scaf_stats {
        st.scaffolding = true;
        st.num_scaffolds = scaf_lens.len();
        st.scaffold_total_len = scaf_lens.iter().sum();
        st.scaffold_max_len = scaf_lens.first().copied().unwrap_or(0);
        let (n50, l50) = stats::n50_l50(&scaf_lens);
        st.scaffold_n50 = n50;
        st.scaffold_l50 = l50;
        st.scaffold_gap_bases = s.gap_bases;
        st.placed_contigs = s.placed_contigs;
        st.links_used = s.links_used;
        st.insert_mean = s.insert_mean;
        st.insert_sd = s.insert_sd;
        st.insert_samples = s.insert_samples;
    }
    std::fs::write(&art.json, stats::to_json(&st))?;
    // --pan-graph-assist：把全局延迟裁决记账注入 pan 级 assembly_stats.json
    // （assist 关闭时 pan_assist_summary=None → JSON 逐字节不变）。
    if let Some(s) = &pan_assist_summary {
        let js = std::fs::read_to_string(&art.json)?;
        if let Some(close) = js.rfind("}\n") {
            let mut js = js;
            js.insert_str(close, &reseq_graph::panassist::summary_json_block(s));
            std::fs::write(&art.json, js)?;
        }
    }

    eprintln!(
        "[reseq2gene] 完成: contigs={} total={} bp N50={} L50={} max={} bp GC={:.2}%",
        st.num_contigs,
        st.total_len,
        st.n50,
        st.l50,
        st.max_len,
        st.gc * 100.0
    );
    eprintln!("[reseq2gene] → {}", art.fasta.display());
    eprintln!("[reseq2gene] → {}", art.json.display());
    if st.scaffolding {
        eprintln!("[reseq2gene] → {}", art.scaffolds.display());
        eprintln!("[reseq2gene] → {}", art.placements.display());
    }
    if cfg.gfa {
        eprintln!("[reseq2gene] → {}", art.gfa.display());
    }
    eprintln!(
        "[reseq2gene] 总耗时 {:.2}s ({})",
        t_all.elapsed().as_secs_f64(),
        mem_report()
    );
    Ok(())
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fast_loaders_match_contract() {
        let dir = std::env::temp_dir().join(format!(
            "reseq_fast_loaders_{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("c.fa");
        std::fs::write(
            &fa,
            "\n>NODE_1 length=10 cov=12.5 min_cov=3\nacgt AC\nGT\n\n>NODE_2 cov=2.0 min_cov=9\n\n>NODE_3\nTTA\n",
        )
        .unwrap();
        let us = load_contigs(&fa, 3).unwrap();
        assert_eq!(us.len(), 3);
        assert_eq!(us[0].seq, b"ACGTACGT");
        assert!((us[0].cov_mean - 12.5).abs() < 1e-12);
        assert_eq!(us[0].cov_min, 3);
        assert_eq!(us[0].n_kmers, 6);
        assert_eq!(us[1].seq, b"");
        assert_eq!(us[1].cov_min, 9);
        assert_eq!(us[1].n_kmers, 0);
        assert_eq!(us[2].seq, b"TTA");
        assert_eq!(us[2].cov_mean, 0.0);
        assert_eq!(us[2].cov_min, 0);
        assert_eq!(us[2].n_kmers, 1);

        let bad = dir.join("bad.fa");
        std::fs::write(&bad, "ACGT\n").unwrap();
        assert!(load_contigs(&bad, 3).is_err());

        let links = dir.join("links.tsv");
        std::fs::write(
            &links,
            "scaffold\tpiece\tcontig\tstart\tend\tstrand\tgap_before\n\
SCAFFOLD_1\t1\tNODE_1\t0\t100\t+\t0\n\
SCAFFOLD_1\t2\tNODE_3\t0\t100\t-\t-5\n\
SCAFFOLD_2\t1\tNODE_2\t0\t50\t+\t10\n\
SCAFFOLD_2\t2\tNODE_4\t0\t50\t+\t0\n",
        )
        .unwrap();
        let ls = read_scaffold_links(&links).unwrap();
        assert_eq!(ls.len(), 2);
        assert_eq!((ls[0].c1, ls[0].flip1, ls[0].c2, ls[0].flip2, ls[0].gap), (0, false, 2, true, -5));
        assert_eq!((ls[1].c1, ls[1].flip1, ls[1].c2, ls[1].flip2, ls[1].gap), (1, false, 3, false, 0));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn scaffold_links_reject_bad_rows() {
        let dir = std::env::temp_dir().join(format!("reseq_links_bad_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("links.tsv");
        std::fs::write(&p, "scaffold_1\tchr1\tNODE_0\t0\t100\t+\t0\n").unwrap();
        assert!(read_scaffold_links(&p).is_err());
        std::fs::write(&p, "scaffold_1\tchr1\tNODE_2\t0\t100\t+\tabc\n").unwrap();
        assert!(read_scaffold_links(&p).is_err());
        std::fs::write(&p, "scaffold_1\tchr1\tNODE_2\t0\t100\tx\t0\n").unwrap();
        assert!(read_scaffold_links(&p).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }
}

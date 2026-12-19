//! `reseq2gene panorth`：多基因组的跨物种两两直系同源（LAST + RBH 自实现）。
//!
//! 分工：
//! - 每个物种：GFF CDS → 按转录本拼接翻译为蛋白 → gene 级最长转录本代表；
//! - **LAST**（conda env 同款子进程，复用 [`crate::dupjcvi`] 的定位/执行工具）
//!   做逐对蛋白比对（query=A db=B 一次 lastal 即得 A→B 与 B→A 两个方向的最优）；
//! - **本项目**做 RBH（reciprocal best hit）判定：per-query best 与
//!   per-subject best 互为 + pident ≥ 阈值 + evalue ≤ 上限。
//!
//! 为什么不用 jcvi `catalog ortholog`：其锚点阶段硬编码 P98L0 过滤
//! （identity ≥98% 才当锚），近缘种/等倍型间 3–10% 分歧直接 0 anchors 中止
//! （work/jcvi_probe 原型实测）；而 LAST 原始输出保留了正确的同源对。
//!
//! 与 `dupscan` 的关系：RBH 是"一对一"判定，串联旁系会互相抢 best hit
//! （winner-take-all），跨物种多拷贝关系由 `panloci` 用 union-find
//! （orth 边 ∪ 种内 gang 边）补齐——所以 panorth 只输出高置信一对一边。
//!
//! 产物契约 `#pan-orth v1`（供 `panloci --orth` 消费；列间真实 TAB）：
//! ```text
//! #pan-orth v1
//! #  sp_a   gene_a   sp_b   gene_b   pident   bits
//! spA  gene1  spB    gene2  93.87    412.0
//! ```

use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use reseq_common::error::CommonError;

use crate::builder::revcomp_seq;
use crate::dupjcvi::{fresh_workdir, run};
use crate::protein::Cds;
use crate::target::{parse_attrs, read_reference, RefRecord};

/// 一个参与 pangenome 分析的基因组 + 注释。
#[derive(Debug, Clone)]
pub struct SpeciesInput {
    pub name: String,
    pub genome: PathBuf,
    pub gff: PathBuf,
}

#[derive(Debug, Clone)]
pub struct PanorthParams {
    /// 定位 lastdb/lastal 用的 conda env python（同级 bin 优先）
    pub python: String,
    /// 中间目录（默认临时目录；结束即删，除非 keep_work）
    pub workdir: Option<PathBuf>,
    /// RBH 最低比对 identity（百分比）
    pub min_id: f64,
    /// lastal -e 与逐边 evalue 上限（字符串透传）
    pub evalue: String,
    /// 总线程预算
    pub threads: usize,
    /// 并行物种对数（0 = 自动：min(4, 对数)）
    pub parallel_pairs: usize,
    pub keep_work: bool,
}

impl Default for PanorthParams {
    fn default() -> Self {
        Self {
            python: "python3".into(),
            workdir: None,
            min_id: 60.0,
            evalue: "0.01".into(),
            threads: 1,
            parallel_pairs: 0,
            keep_work: false,
        }
    }
}

/// 基因级蛋白代表（最长转录本）+ 基因体坐标（坐标属该物种自己的参考空间）。
#[derive(Debug, Clone)]
pub struct GeneProt {
    pub name: String,
    pub seqid: String,
    pub lo: i64,
    pub hi: i64,
    /// 氨基酸单字母序列（stop/未知 = X）
    pub prot: Vec<u8>,
}

/// RBH 直系的无向边（a < b 为 --species 输入序下标；排序后写入契约）。
#[derive(Debug, Clone, PartialEq)]
pub struct OrthEdge {
    pub a: usize,
    pub gene_a: String,
    pub b: usize,
    pub gene_b: String,
    pub pident: f64,
    pub bits: f64,
}

#[derive(Debug, Default, Clone)]
pub struct PanorthStats {
    /// 每物种参与比对的基因数
    pub genes: Vec<usize>,
    /// BlastTab 有效比对行数（全部对）
    pub hit_rows: usize,
    /// 互为 best 但 pident 低于阈值被丢弃的对数
    pub below_id: usize,
    /// 最终边数
    pub edges: usize,
}

const AA_CHARS: &[u8; 32] = b"ACDEFGHIKLMNPQRSTVWYXXXXXXXXXXXX";

fn translate_cds_seq(dna: &[u8], skip: usize) -> Vec<u8> {
    let mut i = skip.min(dna.len());
    let mut out = Vec::with_capacity((dna.len() - i) / 3);
    while i + 3 <= dna.len() {
        out.push(AA_CHARS[crate::protein::codon_aa(&dna[i..i + 3]) as usize & 31]);
        i += 3;
    }
    out
}

/// 单个物种：基因组 + GFF → gene 级蛋白列表（IO 壳，核心见 [`gene_proteins`]）。
pub fn species_proteins(genome: &Path, gff: &Path) -> Result<Vec<GeneProt>, CommonError> {
    let refs = read_reference(genome)?;
    let cds = crate::protein::parse_cds(gff)?;
    let mut text = String::new();
    {
        use std::io::Read;
        reseq_common::io_util::open_maybe_gz(gff)?.read_to_string(&mut text)?;
    }
    Ok(gene_proteins(&refs, &text, &cds))
}

/// 核心（无 IO；`panloci` 复用同一入口避免二次读基因组）：
/// 基因组序列 + GFF 文本 + CDS 列表 → gene 级蛋白列表。
///
/// 转录本 = CDS 按 parent 聚合（plus 沿坐标升序拼接；minus 降序 + 逐段
/// revcomp，skip = 最上游段的 phase）；gene = parent 沿 GFF 层级
/// （mRNA → gene）解析后的显示名，多转录本取最长。输出顺序 = GFF gene 行
/// 出现序（扁平注释 = CDS parent 首现序），确定性。
pub fn gene_proteins(refs: &[RefRecord], text: &str, cds: &[Cds]) -> Vec<GeneProt> {
    let seq_idx: HashMap<&str, usize> = refs
        .iter()
        .enumerate()
        .map(|(i, r)| (r.accession.as_str(), i))
        .collect();

    // ---- GFF 层级：gene 行（显示名 + 基因体）、mRNA→gene ----
    let mut tx2gene: HashMap<String, String> = HashMap::new();
    let mut gene_disp: HashMap<String, String> = HashMap::new();
    let mut gene_body: HashMap<String, (String, i64, i64)> = HashMap::new();
    let mut gene_order: Vec<String> = Vec::new(); // gene ID，注释出现序
    for line in text.lines() {
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let attrs = parse_attrs(f[8]);
        let id = match attrs.get("ID") {
            Some(v) => v.as_str(),
            None => continue,
        };
        match f[2] {
            "gene" => {
                let disp = ["Name", "gene_name", "gene", "ID"]
                    .iter()
                    .find_map(|k| attrs.get(*k).map(|s| s.replace(char::is_whitespace, "_")))
                    .unwrap_or_else(|| id.to_string());
                if let Ok(s) = f[3].parse::<i64>() {
                    if let Ok(e) = f[4].parse::<i64>() {
                        if !gene_disp.contains_key(id) {
                            gene_order.push(id.to_string());
                        }
                        gene_disp.insert(id.to_string(), disp);
                        gene_body.insert(id.to_string(), (f[0].to_string(), s - 1, e));
                    }
                }
            }
            "mRNA" | "transcript" => {
                if let Some(par) = attrs.get("Parent") {
                    tx2gene.insert(id.to_string(), par.clone());
                }
            }
            _ => {}
        }
    }

    // ---- 转录本级蛋白 ----
    let mut by_parent: HashMap<String, Vec<&Cds>> = HashMap::new();
    for c in cds {
        if c.parent.is_empty() {
            continue;
        }
        by_parent.entry(c.parent.clone()).or_default().push(c);
    }
    // gene 显示名 → (注释序, 最长蛋白, 体坐标)。flat 注释（parent 无 gene 行）
    // 用 parent 名本身 + CDS 包络，排序沉底。
    const FLAT_ORDER: usize = usize::MAX / 2;
    let mut best: HashMap<String, (usize, GeneProt)> = HashMap::new();
    let mut parents: Vec<&String> = by_parent.keys().collect();
    parents.sort(); // HashMap 遍历序不定 → 固定 parent 名序（同显示名时结果确定）
    for parent in parents {
        let group = &by_parent[parent];
        // 坐标核验：全部 CDS 落在同一参考序列内
        let Some(&si) = seq_idx.get(group[0].seqid.as_str()) else {
            continue;
        };
        if group.iter().any(|c| c.seqid != group[0].seqid) {
            continue;
        }
        let mut sorted: Vec<&Cds> = group.iter().copied().collect();
        sorted.sort_by_key(|c| (c.start, c.end));
        let seq = &refs[si].seq;
        let minus = sorted[0].minus;
        let mut dna: Vec<u8> = Vec::new();
        let skip: usize;
        let mut hull = (i64::MAX, i64::MIN);
        let mut ok = true;
        for c in &sorted {
            let (Ok(s), Ok(e)) = (usize::try_from(c.start), usize::try_from(c.end)) else {
                ok = false;
                break;
            };
            if e > seq.len() || s >= e {
                ok = false;
                break;
            }
            hull = (hull.0.min(c.start), hull.1.max(c.end));
            if c.minus != minus {
                ok = false; // 混合朝向注释：整条转录本弃用
                break;
            }
        }
        if !ok {
            continue;
        }
        if minus {
            // 最上游 = 最大坐标段；其 phase 为翻译起始偏移
            skip = sorted.last().map(|c| c.phase % 3).unwrap_or(0);
            for c in sorted.iter().rev() {
                dna.extend_from_slice(&revcomp_seq(&seq[c.start as usize..c.end as usize]));
            }
        } else {
            skip = sorted[0].phase % 3;
            for c in sorted.iter() {
                dna.extend_from_slice(&seq[c.start as usize..c.end as usize]);
            }
        }
        let prot = translate_cds_seq(&dna, skip);
        if prot.is_empty() {
            continue;
        }
        // transcript → gene 显示名（GFF 层级；断链 = 扁平注释用 parent 原名）
        let gid = tx2gene.get(parent.as_str());
        let key = gid.map(String::as_str).or(Some(parent.as_str()));
        let (name, order, body) = match key.and_then(|g| gene_disp.get(g)) {
            Some(disp) => (
                disp.clone(),
                key.and_then(|g| gene_order.iter().position(|x| x == g)).unwrap_or(FLAT_ORDER),
                key.and_then(|g| gene_body.get(g)).cloned(),
            ),
            None => (
                parent.replace(char::is_whitespace, "_"),
                FLAT_ORDER,
                None,
            ),
        };
        let (seqid, lo, hi) = body.unwrap_or((group[0].seqid.clone(), hull.0, hull.1));
        let cand = GeneProt { name, seqid, lo, hi, prot };
        match best.get(&cand.name) {
            Some((_, cur)) if cur.prot.len() >= cand.prot.len() => {}
            _ => {
                best.insert(cand.name.clone(), (order, cand));
            }
        }
    }
    let mut out: Vec<(usize, GeneProt)> = best.into_values().collect();
    out.sort_by_key(|(order, g)| (*order, g.name.clone()));
    out.into_iter().map(|(_, g)| g).collect()
}

/// BlastTab 有效比对行（query/subject 已回映射为全局基因下标）。
#[derive(Debug, Clone, Copy)]
struct Hit {
    q: usize,
    s: usize,
    pid: f64,
    bits: f64,
    ev: f64,
}

fn hit_better(cand: &Hit, cur: &Hit) -> bool {
    // bits 高者胜；并列 evalue 小者；再并列 subject 下标小者（确定性）
    cand.bits > cur.bits
        || (cand.bits == cur.bits && cand.ev < cur.ev)
        || (cand.bits == cur.bits && cand.ev == cur.ev && cand.s < cur.s)
}

/// 从一对物种的比对行提取 RBH：per-query best 与 per-subject best 互指，
/// pident ≥ min_id、evalue ≤ ev_cap（None = 不再过滤，交给 lastal -e）。
fn rbh_from_hits(
    hits: &[Hit],
    min_id: f64,
    ev_cap: Option<f64>,
    below_id: &mut usize,
) -> Vec<Hit> {
    let mut best_q: HashMap<usize, &Hit> = HashMap::new();
    let mut best_s: HashMap<usize, &Hit> = HashMap::new();
    for h in hits {
        if let Some(cap) = ev_cap {
            if h.ev > cap {
                continue;
            }
        }
        match best_q.get(&h.q) {
            Some(cur) if !hit_better(h, cur) => {}
            _ => {
                best_q.insert(h.q, h);
            }
        }
        let cur = best_s.entry(h.s).or_insert(h);
        if hit_better(h, cur) {
            *cur = h;
        }
    }
    let mut out = Vec::new();
    // 确定性：按 query 下标序遍历
    let mut qs: Vec<usize> = best_q.keys().copied().collect();
    qs.sort_unstable();
    for q in qs {
        let h = best_q[&q];
        if best_s.get(&h.s).map(|r| r.q) == Some(q) {
            if h.pid < min_id {
                *below_id += 1;
                continue;
            }
            out.push(*h);
        }
    }
    out
}

/// 解析 lastal BlastTab stdout → 比对行（rsg 前缀 + ≥12 字段 + 对侧合法）。
fn parse_blasttab(
    text: &str,
    id2gene: &HashMap<String, usize>,
    pair_ok: &dyn Fn(usize, usize) -> bool,
) -> (Vec<Hit>, usize) {
    let mut hits = Vec::new();
    let mut rows = 0usize;
    for line in text.lines() {
        if !line.starts_with("rsg") || line.split('\t').count() < 12 {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let (Some(&q), Some(&s)) = (id2gene.get(f[0]), id2gene.get(f[1])) else {
            continue;
        };
        if !pair_ok(q, s) || q == s {
            continue;
        }
        let (Ok(pid), Ok(ev), Ok(bits)) = (f[2].parse::<f64>(), f[10].parse::<f64>(), f[11].parse::<f64>())
        else {
            continue;
        };
        rows += 1;
        hits.push(Hit { q, s, pid, bits, ev });
    }
    (hits, rows)
}

fn write_faa(path: &Path, genes: &[(String, Vec<u8>)]) -> Result<(), CommonError> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    for (id, seq) in genes {
        writeln!(w, ">{id}")?;
        w.write_all(seq)?;
        w.write_all(b"\n")?;
    }
    w.flush()?;
    Ok(())
}

fn tail(s: &str) -> String {
    s.trim().lines().rev().take(4).collect::<Vec<_>>().join(" | ")
}

fn cleanup_wd(wd: &Path, keep: bool) {
    if !keep {
        let _ = std::fs::remove_dir_all(wd);
    }
}

/// 主入口：逐物种抽蛋白 → 两两 LAST+RBH → 全局边集（写入前排序）。
pub fn run_panorth(
    species: &[SpeciesInput],
    p: &PanorthParams,
) -> Result<(Vec<OrthEdge>, PanorthStats), CommonError> {
    let mut st = PanorthStats::default();
    if species.len() < 2 {
        return Err(CommonError::Param("panorth 需要至少 2 个 --species".into()));
    }
    if species.len() > 32 {
        return Err(CommonError::Param(format!(
            "panorth 物种数上限 32（两两比对爆炸）: {}",
            species.len()
        )));
    }
    let names: Vec<&str> = species.iter().map(|s| s.name.as_str()).collect();
    for (i, a) in names.iter().enumerate() {
        for b in &names[i + 1..] {
            if a == b {
                return Err(CommonError::Param(format!("物种名重复: {a}")));
            }
        }
    }

    let base = match &p.workdir {
        Some(w) => w.clone(),
        None => std::env::temp_dir(),
    };
    let wd = fresh_workdir(&base, "reseq-panorth")?;

    // ---- 1. 逐物种抽蛋白（串行：同一时刻只驻留一套基因组） ----
    // 全局基因表：rsg{gi:06} → (species_idx, gene)
    let mut gene_species: Vec<usize> = Vec::new();
    let mut gene_name: Vec<String> = Vec::new();
    let mut id2gene: HashMap<String, usize> = HashMap::new();
    let mut per_species_faa: Vec<(PathBuf, usize)> = Vec::new(); // (faa 路径, 基因数)
    for (si, sp) in species.iter().enumerate() {
        let gps = species_proteins(&sp.genome, &sp.gff)?;
        st.genes.push(gps.len());
        let mut recs: Vec<(String, Vec<u8>)> = Vec::with_capacity(gps.len());
        for g in &gps {
            let gid = gene_name.len();
            let safe = format!("rsg{gid:06}");
            id2gene.insert(safe.clone(), gid);
            gene_species.push(si);
            gene_name.push(g.name.clone());
            recs.push((safe, g.prot.clone()));
        }
        let faa = wd.join(format!("g{si}.faa"));
        write_faa(&faa, &recs)?;
        per_species_faa.push((faa, gps.len()));
    }

    // ---- 2. 两两比对（chunk 间并行、chunk 内串行；lastal 线程 = 预算/并行度） ----
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for i in 0..species.len() {
        for j in i + 1..species.len() {
            pairs.push((i, j));
        }
    }
    let npairs = if p.parallel_pairs == 0 {
        pairs.len().min(4)
    } else {
        p.parallel_pairs.min(pairs.len())
    }
    .max(1);
    let pair_threads = (p.threads / npairs).max(1);
    let th = pair_threads.to_string();
    let ev_cap = p.evalue.parse::<f64>().ok();
    let chunk = pairs.len().div_ceil(npairs);

    let results: Vec<Result<PairOut, CommonError>> = pairs
        .par_chunks(chunk)
        .map(|chunk| -> Result<PairOut, CommonError> {
            let mut acc = PairOut::default();
            for &(i, j) in chunk {
                let sub = wd.join(format!("p{i:02}x{j:02}"));
                std::fs::create_dir_all(&sub)?;
                std::fs::copy(&per_species_faa[j].0, sub.join("db.faa"))?;
                std::fs::copy(&per_species_faa[i].0, sub.join("q.faa"))?;
                // -p：强制蛋白字母表（LAST 默认把一切输入当核酸解读）
                let (rc, _o, e) = run("lastdb", &["-p", "db", "db.faa"], &sub, &p.python)?;
                if rc != 0 {
                    return Err(CommonError::Param(format!("lastdb 失败(rc={rc}): {}", tail(&e))));
                }
                let (rc, out, e) = run(
                    "lastal",
                    &["-f", "BlastTab", "-e", &p.evalue, "-P", &th, "db", "q.faa"],
                    &sub,
                    &p.python,
                )?;
                if rc != 0 {
                    return Err(CommonError::Param(format!("lastal 失败(rc={rc}): {}", tail(&e))));
                }
                // q 必须来自 query 侧物种 i；s 只要求属于本对（j 侧）
                let (hits, rows) =
                    parse_blasttab(&out, &id2gene, &|q, s| gene_species[q] == i && gene_species[s] == j);
                acc.hit_rows += rows;
                for h in rbh_from_hits(&hits, p.min_id, ev_cap, &mut acc.below) {
                    acc.raw.push(h);
                }
                if !p.keep_work {
                    let _ = std::fs::remove_dir_all(&sub);
                }
            }
            Ok(acc)
        })
        .collect();

    // ---- 3. 汇总：全局排序 + 契约边 ----
    let mut edges: Vec<OrthEdge> = Vec::new();
    for r in results {
        let r = r?;
        st.hit_rows += r.hit_rows;
        st.below_id += r.below;
        for h in r.raw {
            let (a, b) = (gene_species[h.q], gene_species[h.s]);
            let (ga, gb) = (gene_name[h.q].clone(), gene_name[h.s].clone());
            let (ra, rb) = if a <= b { (ga, gb) } else { (gb, ga) };
            edges.push(OrthEdge {
                a: a.min(b),
                gene_a: ra,
                b: a.max(b),
                gene_b: rb,
                pident: h.pid,
                bits: h.bits,
            });
        }
    }
    edges.sort_by(|x, y| {
        (x.a, &x.gene_a, x.b, &x.gene_b).cmp(&(y.a, &y.gene_a, y.b, &y.gene_b))
    });
    st.edges = edges.len();
    cleanup_wd(&wd, p.keep_work);
    Ok((edges, st))
}

#[derive(Default)]
struct PairOut {
    raw: Vec<Hit>,
    hit_rows: usize,
    below: usize,
}

/// 写 `#pan-orth v1` 契约。species_names 把 edge 的物种下标映射为名字。
pub fn write_orth(
    path: &Path,
    species_names: &[String],
    edges: &[OrthEdge],
) -> Result<(), CommonError> {
    let mut w = std::io::BufWriter::new({
        if let Some(d) = path.parent() {
            if !d.as_os_str().is_empty() {
                std::fs::create_dir_all(d)?;
            }
        }
        std::fs::File::create(path)?
    });
    writeln!(w, "#pan-orth v1")?;
    writeln!(w, "#\tsp_a\tgene_a\tsp_b\tgene_b\tpident\tbits")?;
    for e in edges {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.2}\t{:.1}",
            species_names[e.a], e.gene_a, species_names[e.b], e.gene_b, e.pident, e.bits
        )?;
    }
    w.flush()?;
    Ok(())
}

/// 读契约（panloci 消费）：物种名须能在 names 中定位；边方向按当前输入序归一。
pub fn read_orth(path: &Path, names: &[String]) -> Result<Vec<OrthEdge>, CommonError> {
    let text = std::fs::read_to_string(path)?;
    let mut version_checked = false;
    let mut out = Vec::new();
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            if !version_checked {
                if line.trim_end() != "#pan-orth v1" {
                    return Err(CommonError::Param(format!(
                        "pan-orth 契约版本不符（需要 '#pan-orth v1'）: {line}"
                    )));
                }
                version_checked = true;
            }
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 6 {
            return Err(CommonError::Param(format!("pan-orth 行字段数错误: {line}")));
        }
        let lookup = |n: &str| -> Result<usize, CommonError> {
            names.iter().position(|s| s == n).ok_or_else(|| {
                CommonError::Param(format!("pan-orth 物种名不在当前 --species 列表: {n}"))
            })
        };
        let (ai, bi) = (lookup(f[0])?, lookup(f[2])?);
        let (Ok(pid), Ok(bits)) = (f[4].parse::<f64>(), f[5].parse::<f64>()) else {
            return Err(CommonError::Param(format!("pan-orth 数值列错误: {line}")));
        };
        if !pid.is_finite() || !(0.0..=100.0).contains(&pid) || !bits.is_finite() || bits < 0.0 {
            return Err(CommonError::Param(format!("pan-orth 数值越界: {line}")));
        }
        out.push(OrthEdge {
            a: ai.min(bi),
            gene_a: if ai <= bi { f[1].to_string() } else { f[3].to_string() },
            b: ai.max(bi),
            gene_b: if ai <= bi { f[3].to_string() } else { f[1].to_string() },
            pident: pid,
            bits,
        });
    }
    if !version_checked {
        return Err(CommonError::Param("pan-orth 缺少 '#pan-orth v1' 头".into()));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(q: usize, s: usize, pid: f64, bits: f64, ev: f64) -> Hit {
        Hit { q, s, pid, bits, ev }
    }

    #[test]
    fn rbh_requires_reciprocal_best_and_identity() {
        // q0↔s0 互指 ✓；q1 的 best 是 s0，但 s0 的 best 是 q0 → q1 无边（winner-take-all）
        // q2↔s2 互指但 pid 低于阈值 → 计入 below
        let hits = vec![
            hit(0, 0, 90.0, 100.0, 1e-30),
            hit(0, 1, 80.0, 90.0, 1e-20),
            hit(1, 0, 85.0, 95.0, 1e-25),
            hit(1, 2, 70.0, 30.0, 1e-10),
            hit(2, 2, 55.0, 40.0, 1e-5),
        ];
        let mut below = 0usize;
        let rbh = rbh_from_hits(&hits, 60.0, None, &mut below);
        assert_eq!(rbh.len(), 1);
        assert_eq!((rbh[0].q, rbh[0].s), (0, 0));
        assert_eq!(below, 1);
        // evalue 上限可进一步收紧
        let mut below2 = 0usize;
        let rbh2 = rbh_from_hits(&hits, 60.0, Some(1e-24), &mut below2);
        assert!(rbh2.is_empty() || rbh2[0].ev <= 1e-24);
    }

    #[test]
    fn blasttab_parse_skips_junk_and_unknown() {
        let id2gene: HashMap<String, usize> = [("rsg000000", 0usize), ("rsg000001", 1)]
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect();
        let good = "rsg000000\trsg000001\t93.87\t600\t20\t5\t1\t600\t1\t600\t1e-120\t412.0";
        let text = format!("# Fields: blah\n{good}\n{good}\nshort\tline\nBOGUS\tx\ty\n");
        let (hits, rows) = parse_blasttab(&text, &id2gene, &|_, _| true);
        assert_eq!(rows, 2);
        assert_eq!((hits[0].pid, hits[0].bits, hits[0].ev), (93.87, 412.0, 1e-120));
    }

    #[test]
    fn orth_tsv_roundtrip_normalizes_direction() {
        let names: Vec<String> = vec!["alpha".into(), "beta".into()];
        let edges = vec![OrthEdge {
            a: 0,
            gene_a: "g1".into(),
            b: 1,
            gene_b: "h7".into(),
            pident: 91.5,
            bits: 412.0,
        }];
        let path = std::env::temp_dir().join(format!("panorth_rt_{}.tsv", std::process::id()));
        write_orth(&path, &names, &edges).unwrap();
        let back = read_orth(&path, &names).unwrap();
        assert_eq!(back, edges);
        // 物种集换一个顺序读入：a/b 下标按新序归一
        let rev: Vec<String> = vec!["beta".into(), "alpha".into()];
        let back2 = read_orth(&path, &rev).unwrap();
        assert_eq!(
            (back2[0].a, back2[0].gene_a.as_str(), back2[0].b),
            (0usize, "h7", 1usize)
        );
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn read_orth_rejects_foreign_species_and_version() {
        let names = vec!["a".to_string(), "b".to_string()];
        let dir = std::env::temp_dir().join(format!("panorth_neg_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p1 = dir.join("badver.tsv");
        std::fs::write(&p1, "#pan-orth v0\nx\n").unwrap();
        assert!(read_orth(&p1, &names).is_err());
        let p2 = dir.join("badsp.tsv");
        std::fs::write(&p2, "#pan-orth v1\nghost\tg1\tb\th1\t90.0\t10.0\n").unwrap();
        assert!(read_orth(&p2, &names).is_err());
        let p3 = dir.join("noheader.tsv");
        std::fs::write(&p3, "a\tg1\tb\th1\t90.0\t10.0\n").unwrap();
        assert!(read_orth(&p3, &names).is_err());
        let p4 = dir.join("nan.tsv");
        std::fs::write(&p4, "#pan-orth v1\na\tg1\tb\th1\tNaN\t10.0\n").unwrap();
        assert!(read_orth(&p4, &names).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    // ---- species_proteins：合成小基因组 + GFF（plus 多段 / minus / flat） ----

    fn codon_stream(n_codons: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        let mut rnd = || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (x >> 33) as usize
        };
        let mut out = Vec::with_capacity(n_codons * 3);
        while out.len() < n_codons * 3 {
            let c: Vec<u8> = (0..3).map(|_| b"ACGT"[rnd() % 4]).collect();
            if crate::protein::codon_aa(&c) != b'*' {
                out.extend_from_slice(&c);
            }
        }
        out
    }

    #[test]
    fn species_proteins_strands_multicds_and_flat() {
        // 布局：N×100 | plus gA = CDS e1(150bp)+e2(150bp) 中间夹 100bp 内含子
        //       | N×400 | minus gB = 单 CDS 60bp | N×100
        let e1 = codon_stream(50, 7);
        let e2 = codon_stream(50, 8);
        let mcds = codon_stream(20, 9);
        let mut dna = vec![b'N'; 100];
        let plus_start = dna.len(); // gA 基因体起点（0-based）
        dna.extend_from_slice(&e1);
        dna.extend(std::iter::repeat(b'N').take(100));
        dna.extend_from_slice(&e2);
        let plus_end = dna.len();
        dna.extend(std::iter::repeat(b'N').take(400));
        let minus_start = dna.len();
        dna.extend_from_slice(&mcds);
        let minus_end = dna.len();
        dna.extend(std::iter::repeat(b'N').take(100));

        let dir = std::env::temp_dir().join(format!("panorth_sp_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("g.fa");
        {
            let mut w = std::fs::File::create(&fa).unwrap();
            writeln!(w, ">chr1").unwrap();
            for c in dna.chunks(60) {
                w.write_all(c).unwrap();
                w.write_all(b"\n").unwrap();
            }
        }
        let gff = dir.join("a.gff3");
        let e2_start = plus_start + e1.len() + 100; // e2 的 0-based 起点
        let flat_end = plus_start + 30; // flat 基因 gC 借用 gA 体内前 30bp（与 gA 重叠无妨）
        let gff_text = concat!(
            "##gff-version 3\n",
            "chr1\t.\tgene\t{a1}\t{a2}\t.\t+\t.\tID=gA;Name=gA\n",
            "chr1\t.\tmRNA\t{a1}\t{a2}\t.\t+\t.\tID=gA.m1;Parent=gA\n",
            "chr1\t.\tCDS\t{a1}\t{e1e}\t.\t+\t0\tID=gA.c1;Parent=gA.m1\n",
            "chr1\t.\tCDS\t{e2s}\t{a2}\t.\t+\t0\tID=gA.c2;Parent=gA.m1\n",
            "chr1\t.\tgene\t{b1}\t{b2}\t.\t-\t.\tID=gB;Name=gB\n",
            "chr1\t.\tmRNA\t{b1}\t{b2}\t.\t-\t.\tID=gB.m1;Parent=gB\n",
            "chr1\t.\tCDS\t{b1}\t{b2}\t.\t-\t0\tID=gB.c1;Parent=gB.m1\n",
            "chr1\t.\tCDS\t{a1}\t{f2}\t.\t+\t0\tID=gC.c1;Parent=gC\n",
        )
        .replace("{a1}", &(plus_start + 1).to_string())
        .replace("{a2}", &plus_end.to_string())
        .replace("{e1e}", &(plus_start + e1.len()).to_string())
        .replace("{e2s}", &(e2_start + 1).to_string())
        .replace("{b1}", &(minus_start + 1).to_string())
        .replace("{b2}", &minus_end.to_string())
        .replace("{f2}", &flat_end.to_string());
        std::fs::write(&gff, gff_text).unwrap();
        let gps = species_proteins(&fa, &gff).unwrap();
        assert_eq!(gps.len(), 3, "{:?}", gps.iter().map(|g| &g.name).collect::<Vec<_>>());
        let ga = gps.iter().find(|g| g.name == "gA").unwrap();
        let gb = gps.iter().find(|g| g.name == "gB").unwrap();
        let gc = gps.iter().find(|g| g.name == "gC").unwrap();
        // plus 两段：翻译 = e1‖e2；minus：revcomp 翻译
        assert_eq!(ga.prot, translate_cds_seq(&[e1.as_slice(), e2.as_slice()].concat(), 0));
        assert_eq!(gb.prot, translate_cds_seq(&revcomp_seq(&mcds), 0));
        // gene 体坐标取 gene 行（1-based 转 0-based）；flat 取 CDS 包络
        assert_eq!((ga.lo, ga.hi), (plus_start as i64, plus_end as i64));
        assert_eq!((gb.lo, gb.hi), (minus_start as i64, minus_end as i64));
        assert_eq!((gc.lo, gc.hi), (plus_start as i64, plus_start as i64 + 30));
        // 注释序：gA(gene 行) 先于 flat gC；minus gB 次之
        assert_eq!(gps[0].name, "gA");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// 环境门控端到端：RESEQ2GENE_JCVI_PY（conda env，LAST 在同级 bin）时，
    /// 2 物种串联 2 拷贝夹具 + 共享单拷贝基因 → RBH 判定符合 winner-take-all。
    #[test]
    fn panorth_fixture_env() {
        let Some(py) = std::env::var_os("RESEQ2GENE_JCVI_PY") else {
            eprintln!("skip: RESEQ2GENE_JCVI_PY 未设置（panorth 端到端需要 LAST）");
            return;
        };
        let py = py.to_string_lossy().into_owned();
        let dir = std::env::temp_dir().join(format!("panorth_it_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        fn lcg(seed: u64) -> impl FnMut() -> u64 {
            let mut x = seed;
            move || {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                x >> 33
            }
        }
        fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
            let mut r = lcg(seed);
            (0..n).map(|_| b"ACGT"[r() as usize % 4]).collect()
        }
        fn mutate(s: &[u8], rate: f64, seed: u64) -> Vec<u8> {
            let mut r = lcg(seed);
            let mut out = s.to_vec();
            for b in out.iter_mut() {
                if (r() as f64) / ((1u64 << 31) as f64) < rate {
                    *b = b"ACGT"[r() as usize % 4];
                }
            }
            out
        }
        let body = rand_seq(900, 77); // 300 密码子
        let single = rand_seq(900, 78);
        // spA：串联 2 拷贝（1% / 3% 分歧）+ 单拷贝
        let mut sa = vec![b'N'; 500];
        sa.extend(mutate(&body, 0.01, 71));
        sa.extend(rand_seq(800, 79));
        sa.extend(mutate(&body, 0.03, 72));
        sa.extend(rand_seq(800, 80));
        sa.extend(single.clone());
        // spB：同源串联 2 拷贝（1.2% / 3.2%）+ 单拷贝（1%）
        let mut sb = vec![b'N'; 400];
        sb.extend(mutate(&body, 0.012, 73));
        sb.extend(rand_seq(900, 81));
        sb.extend(mutate(&body, 0.032, 74));
        sb.extend(rand_seq(900, 82));
        sb.extend(mutate(&single, 0.01, 75));
        let genes = |s: &str, spans: [(i64, i64); 3]| {
            let mut t = String::from("##gff-version 3\n");
            for (k, (a, b)) in spans.iter().enumerate() {
                let n = format!("g{k}");
                t.push_str(&format!(
                    "{s}\te2e\tgene\t{a}\t{b}\t.\t+\t.\tID={n};Name={n}\n"
                ));
                t.push_str(&format!(
                    "{s}\te2e\tmRNA\t{a}\t{b}\t.\t+\t.\tID={n}.m1;Parent={n}\n"
                ));
                t.push_str(&format!(
                    "{s}\te2e\tCDS\t{a}\t{b}\t.\t+\t0\tID={n}.c1;Parent={n}.m1\n"
                ));
            }
            t
        };
        let write_sp = |tag: &str, seq: &[u8], gff_text: String| -> SpeciesInput {
            let fa = dir.join(format!("{tag}.fa"));
            {
                let mut w = std::fs::File::create(&fa).unwrap();
                writeln!(w, ">{tag}c").unwrap();
                for c in seq.chunks(60) {
                    w.write_all(c).unwrap();
                    w.write_all(b"\n").unwrap();
                }
            }
            let gff = dir.join(format!("{tag}.gff3"));
            std::fs::write(&gff, gff_text).unwrap();
            SpeciesInput { name: tag.into(), genome: fa, gff }
        };
        // spA 拷贝体坐标（GFF 1-based）：501..1400, 2201..3100, 3901..4800
        let sp_a = write_sp("spA", &sa, genes("spAc", [(501, 1400), (2201, 3100), (3901, 4800)]));
        let sp_b = write_sp("spB", &sb, genes("spBc", [(401, 1300), (2201, 3100), (4001, 4900)]));
        let mut p = PanorthParams::default();
        p.python = py;
        p.workdir = Some(dir.join("wd"));
        p.threads = 2;
        p.min_id = 30.0; // 合成随机体：identity 门放宽，只考 RBH 拓扑
        let (edges, st) = run_panorth(&[sp_a, sp_b], &p).unwrap();
        // winner-take-all：串联拷贝对跨物种至多 1 条边；单拷贝 1 条 → ≤2
        assert_eq!(st.genes, vec![3, 3]);
        assert!(!edges.is_empty(), "随机同源体应至少出一条 RBH 边: {st:?}");
        for e in &edges {
            assert!(e.a < e.b, "边方向应归一到物种输入序: {e:?}");
        }
        let single_edges: Vec<&OrthEdge> = edges
            .iter()
            .filter(|e| e.gene_a == "g2" && e.gene_b == "g2")
            .collect();
        assert_eq!(single_edges.len(), 1, "单拷贝 g2↔g2 必成边: {edges:?}");
        let tandem_edges = edges.iter().filter(|e| !(e.gene_a == "g2" && e.gene_b == "g2")).count();
        assert_eq!(tandem_edges, 1, "串联拷贝 winner-take-all 应恰好 1 条边: {edges:?}");
        cleanup_wd(&dir.join("wd"), false);
        assert!(!dir.join("wd").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

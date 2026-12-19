//! 拼接受体蛋白招募通道（`--spliced`）：miniprot 子进程 + cs 无缺口断块投影。
//!
//! 属内 31 样本批实测钉死：missing 基因 **100% 零摆放**——丢点在种子层
//! （DNA 唯一 k-mer 与蛋白 ≥k+3 连续种子在 10–25% 分歧下碎裂），而不是
//! 阈值或恒等度。本通道把**未摆放** contig 交给外部 miniprot 做拼接受体
//! 蛋白比对（ref=contigs，query=参考注释拼接蛋白），再把每条 PAF 记录的
//! `cs:Z` 拆成**无缺口块**，逐块转成带 `qstart` 的摆放：与列投票的无间隙
//! 投影严格兼容——块内 target↔query 1:1，内含子/indel 处强制断开，绝不
//! 跨缺口硬投影（错的方向永远是"少放"而非"错放"）。
//!
//! # cs 契约（miniprot 0.18-r281 微探针实测钉死，非文档推断）
//!
//! 探针 = 无错配/样本+3bp/样本-3bp 三例，cs+cg+PAF 三方账平后写死：
//!
//! - `:n` — n 个匹配密码子：target 前进 **3n**、query 前进 **n**。n 是密码子
//!   计数、无 3 整除约束（`:40` 就是 40 个密码子；曾按碱基对读、坐标缩 3 倍）
//! - `*abcX` — 密码子替换（3nt↔1aa）：target 3、query 1，**不**断块；
//!   `*xXy` 类 lowercase≠3（移码编码如 `*gQ`）→ 断块，query 仍精确 +1aa、
//!   aa 坐标保持可信
//! - `-cct`（lowercase）— target 侧消耗 query 不跟（样本插入/参考删除的投影）：
//!   target 前进 lowercase 长 → 断块；3 整除时 aa 坐标自洽、下游保留可信
//! - `+K`（uppercase 单字母）— query 消耗 target 不跟（样本删除/参考插入的投影）：
//!   query +1 → 断块，aa 坐标自洽、下游保留可信
//! - `~gt298ag` — 内含子：donor2 + 长度 + acceptor2，target 前进 → 断块（aa 保留）
//! - query aa 坐标恒从 `qs` 起沿 N→C 单调前进（反链记录亦然，实测全蛋白
//!   `qs=0,qe=qlen`）；反链记录的 cs 游标从 **`tlen−tend`** 起在 rc 视图推进
//!   （PAF 的 tstart/tend 仅是前向包围盒，不是视图起点），前向坐标 =
//!   `tlen − (view_pos + len)`。
//! - cs 缺失的记录整条弃用并计数（`n_no_cs`），不做猜测降级。
//!
//! 摆放几何：一个 cs 块（query aa 连续、target 连续无缺口）若跨越**参考**
//! 基因的外显子接缝，必须再拆一刀——参考侧投影要求 region 坐标连续。
//! 每块 piece：ref 前向坐标 → region 相对 `start`；contig 前向坐标 →
//! 按 `flip` 换算 `qstart`；`flip = 基因链向 XOR 记录链向`。

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use rustc_hash::{FxHashMap, FxHashSet};

use reseq_common::error::CommonError;

use crate::builder::revcomp_seq;
use crate::protein::{codon_aa, Cds};
use crate::target::{RefRecord, RegionDef};
use crate::types::Unitig;

#[derive(Debug, Clone)]
pub struct SplicedParams {
    /// miniprot 可执行文件（含目录分隔按路径，裸名查 PATH）。
    pub bin: String,
    pub cpu: usize,
    /// 喂给 miniprot 的未摆放 contig 最短长度（碎片是噪声源）。
    pub min_contig: usize,
    /// cs 块最短 target 长度（短块 = 偶然比对风险，直接丢）。
    pub min_block: usize,
    /// miniprot -G 最大内含子。
    pub max_intron: i64,
    /// 同 contig 竞争保留比：AS ≥ frac×该 contig 最优才保留
    /// （旁系同源跨位点假放的防线；方向：宁可少召回）。
    pub keep_frac: f64,
    /// 临时 FASTA 目录（用完即删）。
    pub tmpdir: PathBuf,
    /// PAF 工件落盘路径（启用即写，零命中 = 空文件；产物存在 ⇔ JSON 键存在）。
    pub out_paf: PathBuf,
}

impl Default for SplicedParams {
    fn default() -> Self {
        SplicedParams {
            bin: "miniprot".into(),
            cpu: 4,
            min_contig: 300,
            min_block: 24,
            max_intron: 200_000,
            keep_frac: 0.5,
            tmpdir: PathBuf::from("."),
            out_paf: PathBuf::from("reseq.spliced.paf"),
        }
    }
}

/// 基因的一个 CDS 分段（拼接坐标 ↔ 基因组坐标换算表）。
#[derive(Debug, Clone)]
pub(crate) struct GeneSeg {
    ref_idx: u32,
    lo: i64, // 基因组 0-based inclusive
    hi: i64, // exclusive
    phase: usize,
    aa0: u32, // 段首 aa 在拼接蛋白中的下标
    aa_len: u32,
}

#[derive(Debug, Clone)]
pub(crate) struct GeneRec {
    uniq: String,
    minus: bool,
    segs: Vec<GeneSeg>,
}

/// 一条无缺口摆放块：region 相对坐标 + contig 投影坐标偏移。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SplicedPiece {
    pub contig: usize,
    pub region: usize,
    pub start: i64,
    pub qstart: usize,
    pub len: usize,
    pub flip: bool,
}

#[derive(Debug, Default)]
pub struct SplicedOut {
    pub pieces: Vec<SplicedPiece>,
    pub n_contigs_placed: usize,
    pub n_records: usize,
    pub n_queries: usize,
    /// cs 缺失被弃用的记录数（版本/参数异常信号）。
    pub n_no_cs: usize,
    pub paf: String,
}

const AA_LETTERS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// CDS → 按 Parent 分组的拼接蛋白查询库（与 protein.rs 同款 phase 语义）。
///
/// 分组键 (parent, seqid, minus)，顺序 = GFF 首次出现序（确定性）；
/// 转录序拼接：+ 链坐标升序、- 链降序；遇终止密码子截断；全库名唯一化
/// （同键重名 → `#k` 后缀）；拼接蛋白 <30aa 的组丢弃（无从鉴定）。
pub(crate) fn gene_proteins(refs: &[RefRecord], cds: &[Cds]) -> Vec<(GeneRec, Vec<u8>)> {
    let mut seq_idx = rustc_hash::FxHashMap::<&str, usize>::default();
    for (i, r) in refs.iter().enumerate() {
        seq_idx.insert(r.accession.as_str(), i);
    }
    let mut order: Vec<(String, usize, bool)> = Vec::new();
    let mut groups: rustc_hash::FxHashMap<(String, usize, bool), Vec<&Cds>> =
        rustc_hash::FxHashMap::default();
    for c in cds {
        let Some(&si) = seq_idx.get(c.seqid.as_str()) else {
            continue;
        };
        if c.start < 0 || c.end as usize > refs[si].seq.len() || c.parent.is_empty() {
            continue;
        }
        let key = (c.parent.clone(), si, c.minus);
        if !groups.contains_key(&key) {
            order.push(key.clone());
        }
        groups.entry(key).or_default().push(c);
    }

    let mut name_count = rustc_hash::FxHashMap::<String, usize>::default();
    let mut out: Vec<(GeneRec, Vec<u8>)> = Vec::new();
    for key in order {
        let (parent, si, minus) = key;
        let mut recs: Vec<&Cds> = groups[&(parent.clone(), si, minus)].clone();
        recs.sort_by_key(|c| (if minus { -c.start } else { c.start }, c.end));
        let mut aa: Vec<u8> = Vec::new();
        let mut segs: Vec<GeneSeg> = Vec::new();
        let mut stopped = false;
        for c in recs {
            if stopped {
                break;
            }
            let dna = &refs[si].seq[c.start as usize..c.end as usize];
            let owned;
            let oriented: &[u8] = if c.minus {
                owned = revcomp_seq(dna);
                &owned
            } else {
                dna
            };
            let mut n = 0u32;
            let mut i = c.phase.min(oriented.len());
            while i + 3 <= oriented.len() {
                let code = codon_aa(&oriented[i..i + 3]);
                if code >= 20 {
                    stopped = true; // 末端 stop（注释规范）或中断（截断）
                    break;
                }
                aa.push(code);
                n += 1;
                i += 3;
            }
            if n > 0 {
                segs.push(GeneSeg {
                    ref_idx: si as u32,
                    lo: c.start,
                    hi: c.end,
                    phase: c.phase,
                    aa0: aa.len() as u32 - n,
                    aa_len: n,
                });
            }
        }
        if segs.is_empty() || aa.len() < 30 {
            continue;
        }
        let base = parent.replace([' ', '\t'], "_");
        let uniq = match name_count.get(&base).copied() {
            None => {
                name_count.insert(base.clone(), 1);
                base
            }
            Some(k) => {
                name_count.insert(base.clone(), k + 1);
                format!("{base}#{}", k + 1)
            }
        };
        out.push((GeneRec { uniq, minus, segs }, aa));
    }
    out
}

/// PAF 记录（蛋白 PAF：q 坐标单位=aa；tag 只取 cs:Z 与 AS:i）。
#[derive(Debug, Clone)]
pub struct PafRec {
    pub qname: String,
    pub qs: i64,
    pub qe: i64,
    pub minus: bool,
    pub tname: String,
    pub tlen: i64,
    pub tstart: i64,
    pub tend: i64,
    pub mapq: i32,
    pub score: i64,
    pub cs: Option<String>,
}

/// 解析 miniprot PAF 文本（列序 qname qlen qs qe strand tname tlen tstart
/// tend alen blen mapq tags…）。
pub fn parse_paf(text: &str) -> Result<Vec<PafRec>, CommonError> {
    let mut out = Vec::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            return Err(CommonError::Param(format!("PAF 行字段不足 12 列: {line}")));
        }
        let (qs, qe, tlen, tstart, tend, mapq) = (
            f[2].parse::<i64>(),
            f[3].parse::<i64>(),
            f[6].parse::<i64>(),
            f[7].parse::<i64>(),
            f[8].parse::<i64>(),
            f[11].parse::<i32>(),
        );
        let (qs, qe, tlen, tstart, tend, mapq) = match (qs, qe, tlen, tstart, tend, mapq) {
            (Ok(qs), Ok(qe), Ok(tlen), Ok(tstart), Ok(tend), Ok(mapq)) => {
                (qs, qe, tlen, tstart, tend, mapq)
            }
            _ => return Err(CommonError::Param(format!("PAF 数值列错误: {line}"))),
        };
        if qs > qe || tstart > tend {
            return Err(CommonError::Param(format!("PAF 坐标区间反向: {line}")));
        }
        let mut cs = None;
        let mut score = 0i64;
        for tag in &f[12..] {
            if let Some(v) = tag.strip_prefix("cs:Z:") {
                cs = Some(v.to_string());
            } else if let Some(v) = tag.strip_prefix("AS:i:") {
                score = v
                    .parse()
                    .map_err(|_| CommonError::Param(format!("PAF AS:i 数值错误: {v}")))?;
            }
        }
        out.push(PafRec {
            qname: f[0].to_string(),
            qs,
            qe,
            minus: f[4] == "-",
            tname: f[5].to_string(),
            tlen,
            tstart,
            tend,
            mapq,
            score,
            cs,
        });
    }
    Ok(out)
}

/// cs 走纸带产出的无缺口 run（视图坐标；aa 区间可因契约外 token 失效）。
#[derive(Debug, PartialEq)]
pub struct CsRun {
    /// target 游标：'+' 记录 = contig 前向坐标；'-' 记录 = rc 视图坐标
    pub view_lo: i64,
    pub len: i64,
    pub aa0: i64,
    pub aa_end: i64,
    /// aa 坐标可信（实测合同下 `:` `*3+1` `~` `-3k` `+A` 均自洽保真；仅契约外
    /// token / 非 3 整除 lowercase / 多 aa 星号会永久弃用其后 aa，单调不回勾）
    pub aa_known: bool,
}

struct CsWalk<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> CsWalk<'a> {
    fn digits(&mut self) -> i64 {
        let st = self.i;
        while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
            self.i += 1;
        }
        std::str::from_utf8(&self.b[st..self.i]).ok().and_then(|x| x.parse().ok()).unwrap_or(0)
    }
    fn lower(&mut self) -> i64 {
        let st = self.i;
        while self.i < self.b.len() && self.b[self.i].is_ascii_lowercase() {
            self.i += 1;
        }
        (self.i - st) as i64
    }
    fn upper(&mut self) -> i64 {
        let st = self.i;
        while self.i < self.b.len() && self.b[self.i].is_ascii_uppercase() {
            self.i += 1;
        }
        (self.i - st) as i64
    }
}

/// `cs:Z` → 无缺口 run 列表（纯函数）。反链只影响坐标解释，不影响切分。
pub fn cs_runs(cs: &str, qs: i64, tstart: i64) -> Vec<CsRun> {
    let mut w = CsWalk { b: cs.as_bytes(), i: 0 };
    let mut runs: Vec<CsRun> = Vec::new();
    let mut tcur = tstart;
    let mut aa = qs;
    // 当前打开的 run
    let mut open_lo = tstart;
    let mut open_aa0 = qs;
    let mut open_known = true;
    let mut open = false;
    let mut known = true; // 记录级 aa 可信度（单调不回勾）
    loop {
        if w.i >= w.b.len() {
            break;
        }
        let op = w.b[w.i];
        w.i += 1;
        match op {
            b':' => {
                // 实测合同（miniprot 0.18 微探针，wt/ins/del 三例账平）：
                // ':n' = n 个匹配密码子 → target 走 3n、query 走 n（无移码语义）。
                let n = w.digits();
                if !open {
                    open = true;
                    open_lo = tcur;
                    open_aa0 = aa;
                    open_known = known;
                }
                tcur += 3 * n;
                aa += n;
            }
            b'*' => {
                let tl = w.lower();
                let ul = w.upper();
                if !open {
                    open = true;
                    open_lo = tcur;
                    open_aa0 = aa;
                    open_known = known;
                }
                tcur += tl;
                if ul == 1 {
                    aa += 1; // query 消耗精确（target 边界移位 → 必须断块，aa 仍可信）
                    if tl != 3 {
                        runs.push(CsRun { view_lo: open_lo, len: tcur - open_lo, aa0: open_aa0, aa_end: aa, aa_known: open_known });
                        open = false;
                    }
                } else {
                    aa += ul;
                    open_known = false;
                    runs.push(CsRun { view_lo: open_lo, len: tcur - open_lo, aa0: open_aa0, aa_end: aa, aa_known: false });
                    open = false;
                    known = false;
                }
            }
            // 实测：'+' uppercase=1aa 纯 query 消耗（target 缺失/样本删除），aa 精确；
            // lowercase=target 侧消耗（非 3 整除则 aa 坐标弃用，保守）。两者都断块。
            b'+' | b'-' => {
                let tl = w.lower();
                let ul = w.upper();
                if open {
                    runs.push(CsRun { view_lo: open_lo, len: tcur - open_lo, aa0: open_aa0, aa_end: aa, aa_known: open_known });
                    open = false;
                }
                tcur += tl;
                aa += ul;
                if ul > 1 || (ul == 0 && tl % 3 != 0) {
                    known = false;
                }
            }
            b'~' => {
                let _d = w.lower();
                let n = w.digits();
                let _a = w.lower();
                if open {
                    runs.push(CsRun { view_lo: open_lo, len: tcur - open_lo, aa0: open_aa0, aa_end: aa, aa_known: open_known });
                    open = false;
                }
                tcur += n; // 内含子：query 不动
            }
            _ => {
                if open {
                    runs.push(CsRun { view_lo: open_lo, len: tcur - open_lo, aa0: open_aa0, aa_end: aa, aa_known: open_known });
                    open = false;
                }
                known = false; // 契约外 token
            }
        }
    }
    if open {
        runs.push(CsRun { view_lo: open_lo, len: tcur - open_lo, aa0: open_aa0, aa_end: aa, aa_known: open_known });
    }
    runs
}

/// region 完全包含查询（每个 ref 一份按 start 升序的区间表）。
struct RegionLookup {
    per_ref: FxHashMap<usize, Vec<(i64, i64, usize)>>,
}

impl RegionLookup {
    fn new(regions: &[RegionDef]) -> Self {
        let mut per_ref: FxHashMap<usize, Vec<(i64, i64, usize)>> = FxHashMap::default();
        for (rid, r) in regions.iter().enumerate() {
            per_ref.entry(r.seqid_idx).or_default().push((r.start, r.end, rid));
        }
        for v in per_ref.values_mut() {
            v.sort_unstable_by_key(|x| x.0);
        }
        RegionLookup { per_ref }
    }
    /// 完全包含 [lo,hi) 的 region；跨界一律 None（宁弃不错放）。
    fn contain(&self, ref_idx: usize, lo: i64, hi: i64) -> Option<usize> {
        let list = self.per_ref.get(&ref_idx)?;
        let pos = list.partition_point(|x| x.0 <= lo);
        if pos == 0 {
            return None;
        }
        let (s, e, rid) = list[pos - 1];
        (lo >= s && hi <= e).then_some(rid)
    }
}

/// 定位 miniprot（裸名查 PATH；带目录按路径），失败 → 显式报错不静默降级。
/// G3 起 pub：默认开启通道下 CLI 在任何读段动作**之前**用它做引擎预检
/// （`run_spliced` 内部仍自带同一解析——库层自完备，不依赖调用方守约）。
pub fn resolve_miniprot(bin: &str) -> Result<PathBuf, CommonError> {
    let pb = Path::new(bin);
    if pb.parent().map(|p| !p.as_os_str().is_empty()).unwrap_or(false) {
        return if pb.is_file() {
            Ok(pb.to_path_buf())
        } else {
            Err(CommonError::Param(format!("--miniprot-bin 指定的文件不存在: {}", pb.display())))
        };
    }
    let path = std::env::var_os("PATH").unwrap_or_default();
    std::env::split_paths(&path)
        .map(|d| d.join(bin))
        .find(|p| p.is_file())
        .ok_or_else(|| {
            CommonError::Param(format!(
                "找不到 {bin}：--spliced 需要 miniprot（conda 环境如 busco 里有）；或用 --miniprot-bin 给出完整路径"
            ))
        })
}

/// 跑一次 miniprot 子进程（ref=contigs，query=蛋白），返回 stdout（PAF）。
pub fn run_miniprot(p: &SplicedParams, target: &Path, query: &Path) -> Result<String, CommonError> {
    let resolved = resolve_miniprot(&p.bin)?;
    let out = Command::new(&resolved)
        .args([
            "-t",
            &p.cpu.to_string(),
            "-G",
            &p.max_intron.to_string(),
            &target.to_string_lossy(),
            &query.to_string_lossy(),
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .map_err(|e| CommonError::Param(format!("miniprot 启动失败 ({}): {e}", resolved.display())))?;
    if out.status.code().unwrap_or(-1) != 0 {
        let err = String::from_utf8_lossy(&out.stderr);
        return Err(CommonError::Param(format!(
            "miniprot 退出码非零: {}",
            err.lines().last().unwrap_or("无 stderr")
        )));
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

/// 完整通道：查询库 → 临时 FASTA（未摆放 contig）→ 子进程 → cs 断块 → 摆放。
///
/// `placed`：已被 DNA/蛋白/PE 放置的 contig 不再重复投影——本通道只救
/// 零证据 contig（属内批钉死 missing=100% 零摆放，靶区明确）。
pub fn run_spliced(
    refs: &[RefRecord],
    cds: &[Cds],
    regions: &[RegionDef],
    contigs: &[Unitig],
    placed: &FxHashMap<usize, (usize, i64, bool)>,
    p: &SplicedParams,
) -> Result<SplicedOut, CommonError> {
    let mut out = SplicedOut::default();
    let genes = gene_proteins(refs, cds);
    out.n_queries = genes.len();
    // 先解析引擎路径：配置错误在写大文件之前炸（fail fast）
    resolve_miniprot(&p.bin)?;
    let todo: Vec<usize> = (0..contigs.len())
        .filter(|ci| !placed.contains_key(ci) && contigs[*ci].seq.len() >= p.min_contig)
        .collect();
    let todo_set: FxHashSet<usize> = todo.iter().copied().collect();
    if todo.is_empty() || genes.is_empty() {
        std::fs::write(&p.out_paf, "")?;
        return Ok(out);
    }

    static SPLICED_TMP_SEQ: AtomicU64 = AtomicU64::new(0);
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let seq = SPLICED_TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let uniq = format!("{}_{}_{}", std::process::id(), nanos, seq);
    let qpath = p.tmpdir.join(format!("reseq.spliced_query.{uniq}.faa"));
    let tpath = p.tmpdir.join(format!("reseq.spliced_target.{uniq}.fna"));
    let write_res = (|| -> Result<(), CommonError> {
        use std::io::Write;
        let mut qf = std::fs::File::create(&qpath)?;
        for (g, aa) in &genes {
            writeln!(qf, ">{}", g.uniq)?;
            let s: Vec<u8> = aa.iter().map(|&c| AA_LETTERS[c as usize % 20]).collect();
            qf.write_all(&s)?;
            qf.write_all(b"\n")?;
        }
        let mut tf = std::fs::File::create(&tpath)?;
        for &ci in &todo {
            writeln!(tf, ">N{}", ci)?;
            tf.write_all(&contigs[ci].seq)?;
            tf.write_all(b"\n")?;
        }
        Ok(())
    })();
    let paf = match write_res.and_then(|_| run_miniprot(p, &tpath, &qpath)) {
        Ok(t) => t,
        Err(e) => {
            let _ = std::fs::remove_file(&qpath);
            let _ = std::fs::remove_file(&tpath);
            return Err(e);
        }
    };
    let _ = std::fs::remove_file(&qpath);
    let _ = std::fs::remove_file(&tpath);
    std::fs::write(&p.out_paf, &paf)?;
    out.paf = paf.clone();

    let gene_by_name: FxHashMap<&str, usize> =
        genes.iter().enumerate().map(|(i, (g, _))| (g.uniq.as_str(), i)).collect();
    let recs = parse_paf(&paf)?;
    out.n_records = recs.len();

    // 同 contig 竞争防线：AS 与该 contig 最优比较（见 SplicedParams::keep_frac）
    let mut best: FxHashMap<usize, i64> = FxHashMap::default();
    for r in &recs {
        let Some(ci) = contig_idx(&r.tname) else { continue };
        if !todo_set.contains(&ci) {
            continue;
        }
        let e = best.entry(ci).or_insert(0);
        *e = (*e).max(r.score);
    }
    let lookup = RegionLookup::new(regions);
    let mut placed_here = FxHashSet::<usize>::default();

    'rec: for r in &recs {
        let Some(gi) = gene_by_name.get(r.qname.as_str()).copied() else { continue };
        let Some(ci) = contig_idx(&r.tname) else { continue };
        if !todo_set.contains(&ci) {
            continue;
        }
        if r.score > 0 && (r.score as f64) < best[&ci] as f64 * p.keep_frac {
            continue; // 同一 contig 有更优基因解释 → 跨拷贝假放嫌疑
        }
        let Some(cs) = &r.cs else {
            out.n_no_cs += 1;
            continue;
        };
        let g = &genes[gi].0;
        let clen = contigs[ci].seq.len();
        let flip = g.minus != r.minus; // 基因链 XOR 记录链
        // 实测（夹具 E2 反链记录钉死）：cs 游标在记录视图坐标系推进，起点 =
        // plus: tstart；minus: tlen−tend（反链 PAF 的 tstart/tend 只是前向包围盒）。
        let view0 = if r.minus { r.tlen - r.tend } else { r.tstart };
        for run in cs_runs(cs, r.qs, view0) {
            if run.len < p.min_block as i64 || !run.aa_known || run.aa0 < 0 || run.aa_end <= run.aa0 {
                continue; // aa 几何不可信 → 弃（宁少不错）
            }
            // 视图坐标 → contig 前向
            let (f_lo, f_hi) = if r.minus {
                (r.tlen - (run.view_lo + run.len), r.tlen - run.view_lo)
            } else {
                (run.view_lo, run.view_lo + run.len)
            };
            if f_lo < 0 || f_hi > clen as i64 {
                continue;
            }
            // 外显子接缝拆分（参考侧必须连续）
            for seg in &g.segs {
                let s0 = run.aa0.max(seg.aa0 as i64);
                let s1 = run.aa_end.min((seg.aa0 + seg.aa_len) as i64);
                if s1 <= s0 {
                    continue;
                }
                let (plo, len) = if g.minus {
                    let o0 = seg.phase as i64 + 3 * (s0 - seg.aa0 as i64);
                    let o1 = seg.phase as i64 + 3 * (s1 - seg.aa0 as i64);
                    (seg.hi - o1, (o1 - o0) as usize)
                } else {
                    (seg.lo + seg.phase as i64 + 3 * (s0 - seg.aa0 as i64), ((s1 - s0) * 3) as usize)
                };
                let t0 = f_lo + (s0 - run.aa0) * 3;
                let Some(t1) = t0.checked_add(len as i64) else { continue };
                if t0 < f_lo || t1 > f_hi {
                    continue;
                }
                let Some(rid) = lookup.contain(seg.ref_idx as usize, plo, plo + len as i64) else {
                    continue; // 不落在任何 region 窗（含跨界）
                };
                let qstart = if flip { (clen as i64 - t1) as usize } else { t0 as usize };
                if qstart + len > clen {
                    continue;
                }
                out.pieces.push(SplicedPiece {
                    contig: ci,
                    region: rid,
                    start: plo - regions[rid].start,
                    qstart,
                    len,
                    flip,
                });
                placed_here.insert(ci);
                if out.pieces.len() >= usize::MAX / 4 {
                    break 'rec; // 防失控（实际远达不到）
                }
            }
        }
    }
    // 确定性落盘序
    out.pieces.sort_unstable_by_key(|x| (x.region, x.contig, x.start, x.qstart));
    out.n_contigs_placed = placed_here.len();
    Ok(out)
}

/// 临时 target 名 `N{ci}` → contig 下标。
fn contig_idx(name: &str) -> Option<usize> {
    name.strip_prefix('N')?.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::target::Gene;

    fn fake_cds(seqid: &str, start: i64, end: i64, minus: bool, phase: usize, parent: &str) -> Cds {
        Cds { seqid: seqid.into(), start, end, minus, phase, parent: parent.into() }
    }

    fn gene(start: i64, end: i64, strand: char) -> Gene {
        Gene { seqid: "c1".into(), start, end, name: "g".into(), strand }
    }

    fn region_def() -> RegionDef {
        RegionDef { seqid_idx: 0, start: 1000, end: 50000, genes: vec![gene(1000, 50000, '+')] }
    }

    #[test]
    fn cs_plain_and_concat_runs() {
        // 实测合同：':n' = n 个密码子（target 3n、query n），连续并入一个 run
        let runs = cs_runs(":300:120", 0, 2000);
        assert_eq!(runs.len(), 1);
        assert_eq!((runs[0].view_lo, runs[0].len, runs[0].aa0, runs[0].aa_end), (2000, 1260, 0, 420));
        assert!(runs[0].aa_known);
    }

    #[test]
    fn cs_intron_plus_minus_split() {
        // 实测形态 :300~gt304ag:300 —— '~' 断块、aa 已知
        let runs = cs_runs(":300~gt304ag:300", 0, 2000);
        assert_eq!(runs.len(), 2);
        assert_eq!((runs[0].view_lo, runs[0].len), (2000, 900));
        assert_eq!((runs[1].view_lo, runs[1].len, runs[1].aa0, runs[1].aa_end), (3204, 900, 300, 600));
        assert!(runs[1].aa_known);
        // lowercase '+'：target 侧消耗、query 不动 → 断块；3 整除 aa 保真
        let runs = cs_runs(":90+acg:90", 0, 1000);
        assert_eq!(runs.len(), 2);
        assert_eq!((runs[1].view_lo, runs[1].aa0, runs[1].aa_known), (1273, 90, true));
        // '-cct'（实测样本+3bp 形态）：断块、aa 坐标自洽保真
        let runs = cs_runs(":20*gatH-cac:19", 0, 0);
        assert_eq!(runs.len(), 2);
        assert_eq!((runs[0].view_lo, runs[0].len, runs[0].aa_end), (0, 63, 21));
        assert_eq!((runs[1].view_lo, runs[1].len, runs[1].aa0, runs[1].aa_end), (66, 57, 21, 40));
        assert!(runs[1].aa_known);
        // '+K'（实测样本-1密码子形态）：query +1、target 不动、断块保真
        let runs = cs_runs(":30*aagM+K:8", 0, 0);
        assert_eq!(runs.len(), 2);
        assert_eq!((runs[1].view_lo, runs[1].len, runs[1].aa0), (93, 24, 32));
        // 非 3 整除 lowercase '-'：断块且 aa 永久弃用（含 '~' 也不回勾）
        let runs = cs_runs(":90-tg:30~gt10ag:30", 0, 1000);
        assert!(runs.iter().any(|x| x.view_lo == 1272 && !x.aa_known));
        assert!(!runs.iter().any(|x| x.view_lo > 1272 && x.aa_known));
    }

    #[test]
    fn cs_codon_sub_and_frameshift() {
        // 密码子替换块内延续（实测 :12*cagG*agaE 片段）：12+1+1+3 aa=17、target 51
        let runs = cs_runs(":12*cagG*agaE:3", 0, 100);
        assert_eq!(runs.len(), 1);
        assert_eq!((runs[0].len, runs[0].aa_end), (51, 17));
        // 移码编码 *gQ：query 精确 +1aa，target 边界移位 → 断块、aa 保留
        let runs = cs_runs(":90*gQ:90", 0, 1000);
        assert_eq!(runs.len(), 2);
        assert_eq!(runs[0].aa_end, 91);
        assert_eq!((runs[1].view_lo, runs[1].aa0, runs[1].aa_known), (1271, 91, true));
        // 夹具 E2 实录回归：geneA 3.7kb 内含子 + '*' 替换 + '-cct' 插入编码，
        // 三 run 账平（target 终点 5147 = 记录 tend；aa 终点 487 = 记录 qe）
        let runs = cs_runs(":93*ccaQ:150~gt3700ag:99*acgM:50*gatP-cct:86", 6, 1);
        assert_eq!(runs.len(), 3);
        assert_eq!((runs[0].view_lo, runs[0].len, runs[0].aa0, runs[0].aa_end), (1, 732, 6, 250));
        assert_eq!((runs[1].view_lo, runs[1].len, runs[1].aa0, runs[1].aa_end), (4433, 453, 250, 401));
        assert_eq!((runs[2].view_lo, runs[2].len, runs[2].aa0, runs[2].aa_end), (4889, 258, 401, 487));
        assert!(runs.iter().all(|x| x.aa_known));
    }

    #[test]
    fn paf_parse_basic() {
        let line = "GENE1\t600\t0\t600\t+\tctg1\t6104\t2000\t4104\t1800\t1800\t0\tAS:i:3189\tcs:Z::300~gt304ag:300";
        let recs = parse_paf(line).unwrap();
        assert_eq!(recs.len(), 1);
        let r = &recs[0];
        assert!(!r.minus && r.score == 3189 && r.cs.is_some());
        assert_eq!((r.qs, r.qe, r.tstart, r.tlen), (0, 600, 2000, 6104));
        assert!(parse_paf("junk").is_err());
    }

    #[test]
    fn paf_parse_rejects_malformed_rows() {
        assert!(parse_paf("a\tb\tc").is_err());
        let bad = "GENE1\t600\t0\t600\t+\tctg1\t6104\t2000\t4104\t1800\t1800\t0\tAS:i:xyz";
        assert!(parse_paf(bad).is_err());
    }

    #[test]
    fn gene_proteins_concat_and_seg_table() {
        let mut dna: Vec<u8> = vec![b'A'; 100];
        let c1s = dna.len() as i64;
        for _ in 0..30 {
            dna.extend_from_slice(b"GCT"); // Ala
        }
        let c1e = dna.len() as i64;
        dna.extend_from_slice(&vec![b'C'; 50]);
        let c2s = dna.len() as i64;
        for _ in 0..12 {
            dna.extend_from_slice(b"GGT"); // Gly
        }
        dna.extend_from_slice(b"TAA");
        let c2e = dna.len() as i64 - 3;
        let refs = vec![RefRecord { accession: "c1".into(), seq: dna }];
        let cds = vec![fake_cds("c1", c1s, c1e, false, 0, "gA"), fake_cds("c1", c2s, c2e, false, 0, "gA")];
        let gs = gene_proteins(&refs, &cds);
        assert_eq!(gs.len(), 1);
        let (g, aa) = &gs[0];
        assert_eq!(aa.len(), 42);
        assert_eq!((g.segs[0].aa0, g.segs[0].aa_len, g.segs[1].aa0, g.segs[1].aa_len), (0, 30, 30, 12));
        assert_eq!(aa[0], codon_aa(b"GCT"));
        assert_eq!(aa[31], codon_aa(b"GGT"));
    }

    #[test]
    fn gene_proteins_minus_strand_order_and_names() {
        let mut dna: Vec<u8> = vec![b'G'; 100];
        let left = dna.len() as i64;
        for _ in 0..20 {
            dna.extend_from_slice(b"AGC");
        }
        let left_end = dna.len() as i64;
        dna.extend_from_slice(&vec![b'A'; 60]);
        let right = dna.len() as i64;
        for _ in 0..10 {
            dna.extend_from_slice(b"AGC");
        }
        let right_end = dna.len() as i64;
        let refs = vec![RefRecord { accession: "c1".into(), seq: dna.clone() }];
        let cds = vec![fake_cds("c1", left, left_end, true, 0, "gM"), fake_cds("c1", right, right_end, true, 0, "gM")];
        let gs = gene_proteins(&refs, &cds);
        assert_eq!(gs.len(), 1);
        let (g, aa) = &gs[0];
        assert!(g.minus);
        assert_eq!(aa.len(), 30);
        // 转录序从右段开始（- 链坐标降序）
        assert_eq!((g.segs[0].lo, g.segs[0].aa_len, g.segs[1].lo), (right, 10, left));
        // 同名重复组 → #2 后缀
        let mut dna2: Vec<u8> = vec![b'G'; 40];
        for _ in 0..30 {
            dna2.extend_from_slice(b"AGC");
        }
        let l2 = dna2.len() as i64;
        for _ in 0..30 {
            dna2.extend_from_slice(b"AGC");
        }
        let l2e = dna2.len() as i64;
        let mut refs2 = refs.clone();
        refs2.push(RefRecord { accession: "c2".into(), seq: dna2 });
        // 同 parent 不同 seqid 的组 → #2 后缀
        let cds2 = vec![
            fake_cds("c1", left, left_end, true, 0, "gM"),
            fake_cds("c1", right, right_end, true, 0, "gM"),
            fake_cds("c2", l2, l2e, true, 0, "gM"),
        ];
        let gs2 = gene_proteins(&refs2, &cds2);
        assert_eq!(vec![gs2[0].0.uniq.as_str(), gs2[1].0.uniq.as_str()], ["gM", "gM#2"]);
    }

    #[test]
    fn region_lookup_containment_edges() {
        let lk = RegionLookup::new(std::slice::from_ref(&region_def()));
        assert_eq!(lk.contain(0, 1000, 1030), Some(0));
        assert_eq!(lk.contain(0, 990, 1010), None); // 跨界 → None
        assert_eq!(lk.contain(0, 49990, 50000), Some(0)); // 半开右界恰好压线
    }

    #[test]
    fn miniprot_missing_bin_errors_cleanly() {
        let e = resolve_miniprot("definitely-not-a-real-miniprot-xyz").unwrap_err();
        assert!(format!("{e}").contains("miniprot"));
        let e2 = resolve_miniprot("/no/such/dir/miniprot").unwrap_err();
        assert!(format!("{e2}").contains("--miniprot-bin"));
    }
}

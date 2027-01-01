//! Read-backed polishing：把伪染色体重新比对回真实 reads，用样本自身证据
//! 修正投影/补洞留下的 SNP 与小 indel（不写参考碱基）。
//!
//! 流程：目标 FASTA → `minimap2 -ax sr` 比对 reads → 按坐标排序 BAM →
//! `samtools consensus`（simple 模式、保留 insertion、不输出 deletion 星号、
//! 低深度位置回退参考序列）。共识输出只含部分记录时，其余记录从目标 FASTA
//! 原样保留，并按原顺序写出总 FASTA；原 header 的 `length=` 元数据同步更新。
//!
//! 该步骤依赖外部可选工具 `minimap2` 与 `samtools`（共识子命令），所有中间
//! BAM/临时排序文件写在输出目录旁的 `.polish_work` 中，结束时自动清理。

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PolishAligner {
    Minimap2,
    Minibwa,
}

impl PolishAligner {
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "minimap2" => Some(Self::Minimap2),
            "minibwa" => Some(Self::Minibwa),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Minimap2 => "minimap2",
            Self::Minibwa => "minibwa",
        }
    }
}

#[derive(Clone, Debug)]
pub struct PolishParams {
    pub aligner: PolishAligner,
    pub minimap2_bin: String,
    pub minibwa_bin: String,
    pub samtools_bin: String,
    /// minimap2 线程数（0 在 CLI 侧解析为 `--cpu`，这里按 ≥1 处理）。
    pub threads: usize,
    pub min_mq: u32,
    pub min_depth: u32,
    pub call_fract: f64,
}

impl Default for PolishParams {
    fn default() -> Self {
        Self {
            aligner: PolishAligner::Minibwa,
            minimap2_bin: "minimap2".into(),
            minibwa_bin: "minibwa".into(),
            samtools_bin: "samtools".into(),
            threads: 1,
            min_mq: 20,
            min_depth: 1,
            call_fract: 0.75,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PolishStats {
    pub input_records: usize,
    pub polished_records: usize,
    pub restored_records: usize,
    pub input_bp: u64,
    pub output_bp: u64,
    pub input_n: u64,
    pub output_n: u64,
}

fn tool_err(label: &str, bin: &str, e: io::Error) -> io::Error {
    io::Error::new(
        e.kind(),
        format!(
            "无法启动 {label} ({bin})：{e}；--polish-reads 需要外部可选依赖所选比对器（minimap2 或 minibwa）\
             与 samtools（含 consensus 子命令），可安装到 PATH 或用 --minimap2-bin / --minibwa-bin / --samtools-bin 指定"
        ),
    )
}

/// 预检外部工具可执行；应在任何重活之前调用，缺工具时立即报错。
pub fn check_tools(
    aligner: PolishAligner,
    minimap2_bin: &str,
    minibwa_bin: &str,
    samtools_bin: &str,
) -> io::Result<()> {
    let (aligner_label, aligner_bin, version_arg) = match aligner {
        PolishAligner::Minimap2 => ("minimap2", minimap2_bin, "--version"),
        PolishAligner::Minibwa => ("minibwa", minibwa_bin, "version"),
    };
    for (label, bin, arg) in [
        (aligner_label, aligner_bin, version_arg),
        ("samtools", samtools_bin, "--version"),
    ] {
        let out = Command::new(bin)
            .arg(arg)
            .output()
            .map_err(|e| tool_err(label, bin, e))?;
        if !out.status.success() {
            let msg = String::from_utf8_lossy(&out.stderr);
            let msg = msg.lines().next().unwrap_or("").trim();
            return Err(io::Error::other(format!(
                "{label} ({bin}) {arg} 失败（{}）：{msg}",
                out.status
            )));
        }
    }
    Ok(())
}

enum Lane<'a> {
    Paired(&'a Path, &'a Path),
    Single(&'a Path),
}

fn collect_lanes<'a>(
    left: &'a [PathBuf],
    right: &'a [PathBuf],
    single: &'a [PathBuf],
) -> io::Result<Vec<Lane<'a>>> {
    if left.len() != right.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("paired reads 数量不一致：left={} right={}", left.len(), right.len()),
        ));
    }
    let mut lanes = Vec::with_capacity(left.len() + single.len());
    for (l, r) in left.iter().zip(right.iter()) {
        lanes.push(Lane::Paired(l, r));
    }
    for s in single {
        lanes.push(Lane::Single(s));
    }
    if lanes.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--polish-reads 需要至少一个 reads 输入（--left/--right 或 --single）",
        ));
    }
    Ok(lanes)
}

fn run_mapping_lane(
    lane: &Lane<'_>,
    index: usize,
    align_ref: &Path,
    part_bam: &Path,
    work_dir: &Path,
    p: &PolishParams,
) -> io::Result<()> {
    // 比对器与 samtools sort 同时运行：两者线程数之和不超过 --polish-threads。
    let total_threads = p.threads.max(1);
    let sort_threads = (total_threads / 4).clamp(1, 4);
    let map_threads = total_threads.saturating_sub(sort_threads).max(1);
    let map_threads = map_threads.to_string();
    let (mut mm_cmd, mm_label, mm_bin) = match p.aligner {
        PolishAligner::Minimap2 => {
            let mut c = Command::new(&p.minimap2_bin);
            c.arg("-ax").arg("sr");
            (c, "minimap2", p.minimap2_bin.as_str())
        }
        PolishAligner::Minibwa => {
            let mut c = Command::new(&p.minibwa_bin);
            c.arg("map").arg("-x").arg("sr");
            (c, "minibwa", p.minibwa_bin.as_str())
        }
    };
    mm_cmd.arg("-t").arg(&map_threads).arg(align_ref);
    match lane {
        Lane::Paired(l, r) => {
            mm_cmd.arg(l).arg(r);
        }
        Lane::Single(s) => {
            mm_cmd.arg(s);
        }
    }
    let mut mm = mm_cmd
        .stdout(Stdio::piped())
        .stderr(Stdio::inherit())
        .spawn()
        .map_err(|e| tool_err(mm_label, mm_bin, e))?;
    let mm_out = mm.stdout.take().ok_or_else(|| {
        io::Error::other(format!(
            "无法取得 {mm_label} 标准输出（用于管道给 samtools sort）"
        ))
    })?;
    let sort_threads = sort_threads.to_string();
    let sort_prefix = work_dir.join(format!("sort_{index}"));
    let mut sort = Command::new(&p.samtools_bin)
        .arg("sort")
        .arg("-@")
        .arg(&sort_threads)
        .arg("-T")
        .arg(&sort_prefix)
        .arg("-o")
        .arg(part_bam)
        .arg("-")
        .stdin(Stdio::from(mm_out))
        .stdout(Stdio::null())
        .stderr(Stdio::inherit())
        .spawn()
        .map_err(|e| tool_err("samtools", &p.samtools_bin, e))?;
    let sort_status = sort.wait()?;
    let mm_status = mm.wait()?;
    if !sort_status.success() {
        return Err(io::Error::other(format!("samtools sort 失败（lane {index}）：{sort_status}"),
        ));
    }
    if !mm_status.success() {
        return Err(io::Error::other(format!(
            "{mm_label} 失败（lane {index}）：{mm_status}"
        )));
    }
    Ok(())
}

struct CleanupDir(PathBuf);

impl Drop for CleanupDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// 对 `pseudo` 做 read-backed polishing，输出完整、原顺序的 `out`。
/// `work_dir` 由本函数创建并在返回/失败时清理。
pub fn polish_with_reads(
    pseudo: &Path,
    left: &[PathBuf],
    right: &[PathBuf],
    single: &[PathBuf],
    out: &Path,
    work_dir: &Path,
    p: &PolishParams,
) -> io::Result<PolishStats> {
    let lanes = collect_lanes(left, right, single)?;
    if !pseudo.exists() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("待 polishing 的目标 FASTA 不存在: {}", pseudo.display()),
        ));
    }
    if let Some(parent) = out.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    if work_dir.exists() {
        fs::remove_dir_all(work_dir)?;
    }
    fs::create_dir_all(work_dir)?;
    let _guard = CleanupDir(work_dir.to_path_buf());
    // minimap2 默认会在参考旁写 `<ref>.fai`；若原本没有，结束时清理，避免
    // 在输出目录留下与 target_predict.fa 无关的索引文件。
    struct CleanupFai {
        path: PathBuf,
        existed: bool,
    }
    impl Drop for CleanupFai {
        fn drop(&mut self) {
            if !self.existed {
                let _ = fs::remove_file(&self.path);
            }
        }
    }
    let _fai_guard = CleanupFai {
        path: PathBuf::from(format!("{}.fai", pseudo.display())),
        existed: PathBuf::from(format!("{}.fai", pseudo.display())).exists(),
    };

    // 1) minibwa 先建 BWT 索引（一次，多 lane 复用）；minimap2 直接用 FASTA。
    let align_ref = match p.aligner {
        PolishAligner::Minimap2 => pseudo.to_path_buf(),
        PolishAligner::Minibwa => {
            let prefix = work_dir.join("ref.bwa");
            let status = Command::new(&p.minibwa_bin)
                .arg("index")
                .arg("-t")
                .arg(p.threads.max(1).to_string())
                .arg(pseudo)
                .arg(&prefix)
                .stderr(Stdio::inherit())
                .status()
                .map_err(|e| tool_err("minibwa", &p.minibwa_bin, e))?;
            if !status.success() {
                return Err(io::Error::other(format!("minibwa index 失败：{status}")));
            }
            prefix
        }
    };

    // 2) 每条 lane 比对并排序成 BAM（临时排序文件也落在 work_dir，不碰 /tmp）。
    let mut parts: Vec<PathBuf> = Vec::with_capacity(lanes.len());
    for (i, lane) in lanes.iter().enumerate() {
        let part = work_dir.join(format!("mapped_{i}.bam"));
        run_mapping_lane(lane, i, &align_ref, &part, work_dir, p)?;
        parts.push(part);
    }
    // 3) 多 lane 合并；排序后的 BAM 合并无需重排。
    let aln_bam = if parts.len() == 1 {
        parts[0].clone()
    } else {
        let merged = work_dir.join("mapped.bam");
        let merge_threads = p.threads.clamp(1, 4).to_string();
        let status = Command::new(&p.samtools_bin)
            .arg("merge")
            .arg("-@")
            .arg(&merge_threads)
            .arg("-f")
            .arg("-o")
            .arg(&merged)
            .args(&parts)
            .stderr(Stdio::inherit())
            .status()
            .map_err(|e| tool_err("samtools", &p.samtools_bin, e))?;
        if !status.success() {
            return Err(io::Error::other(format!("samtools merge 失败：{status}"),
            ));
        }
        merged
    };
    // 4) 建索引让 samtools consensus 能按 block 多线程；失败不降级静默。
    let status = Command::new(&p.samtools_bin)
        .arg("index")
        .arg(&aln_bam)
        .stderr(Stdio::inherit())
        .status()
        .map_err(|e| tool_err("samtools", &p.samtools_bin, e))?;
    if !status.success() {
        return Err(io::Error::other(format!("samtools index 失败：{status}"),
        ));
    }
    // 5) 简单共识：样本 reads 为主，低深度/不确定位置由 -T 参考保留原碱基。
    let cons_fa = work_dir.join("consensus.fa");
    let cons_threads = p.threads.clamp(1, 8).to_string();
    let status = Command::new(&p.samtools_bin)
        .arg("consensus")
        .arg("-@")
        .arg(&cons_threads)
        .arg("-T")
        .arg(pseudo)
        .arg("-a")
        .arg("-m")
        .arg("simple")
        .arg("-c")
        .arg(format!("{}", p.call_fract))
        .arg("-d")
        .arg(p.min_depth.to_string())
        .arg("--show-ins")
        .arg("yes")
        .arg("--show-del")
        .arg("no")
        .arg("--min-MQ")
        .arg(p.min_mq.to_string())
        .arg("-f")
        .arg("fasta")
        .arg("-o")
        .arg(&cons_fa)
        .arg(&aln_bam)
        .stderr(Stdio::inherit())
        .status()
        .map_err(|e| tool_err("samtools", &p.samtools_bin, e))?;
    if !status.success() {
        return Err(io::Error::other(format!("samtools consensus 失败：{status}"),
        ));
    }

    // 6) 合并回原记录序：共识未输出的记录保留原序列，header 的 length 更新。
    let tmp_out = PathBuf::from(format!("{}.tmp", out.display()));
    let result = (|| -> io::Result<PolishStats> {
        let orig = BufReader::new(File::open(pseudo)?);
        let cons = BufReader::new(File::open(&cons_fa)?);
        let mut w = BufWriter::with_capacity(1 << 20, File::create(&tmp_out)?);
        let stats = merge_pseudo_fasta(orig, cons, &mut w)?;
        w.flush()?;
        Ok(stats)
    })();
    match result {
        Ok(stats) => {
            fs::rename(&tmp_out, out)?;
            Ok(stats)
        }
        Err(e) => {
            let _ = fs::remove_file(&tmp_out);
            Err(e)
        }
    }
}

struct FastaStream<R: BufRead> {
    r: R,
    pending_header: Option<String>,
    line: String,
    line_no: usize,
}

impl<R: BufRead> FastaStream<R> {
    fn new(r: R) -> Self {
        Self {
            r,
            pending_header: None,
            line: String::new(),
            line_no: 0,
        }
    }

    fn next_record(&mut self) -> io::Result<Option<(String, Vec<u8>)>> {
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                self.line.clear();
                let n = self.r.read_line(&mut self.line)?;
                if n == 0 {
                    return Ok(None);
                }
                self.line_no += 1;
                let s = self.line.trim();
                if s.is_empty() {
                    continue;
                }
                let Some(rest) = s.strip_prefix('>') else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("FASTA 第 {} 行不是 header: {}", self.line_no, s),
                    ));
                };
                let h = rest.trim().to_string();
                if h.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("FASTA 第 {} 行 header 为空", self.line_no),
                    ));
                }
                break h;
            }
        };
        let mut seq = Vec::new();
        loop {
            self.line.clear();
            let n = self.r.read_line(&mut self.line)?;
            if n == 0 {
                break;
            }
            self.line_no += 1;
            let s = self.line.trim();
            if s.is_empty() {
                continue;
            }
            if let Some(rest) = s.strip_prefix('>') {
                self.pending_header = Some(rest.trim().to_string());
                break;
            }
            seq.extend(s.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
        Ok(Some((header, seq)))
    }
}

fn record_name(header: &str) -> io::Result<&str> {
    header
        .split_whitespace()
        .next()
        .filter(|s| !s.is_empty())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "FASTA header 缺少序列名"))
}

/// 把原 header 中的 `length=...` 更新为新序列长度；没有该字段则原样保留。
fn rewrite_length(header: &str, new_len: usize) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut saw = false;
    for tok in header.split_whitespace() {
        if tok.starts_with("length=") {
            out.push(format!("length={new_len}"));
            saw = true;
        } else {
            out.push(tok.to_string());
        }
    }
    if saw {
        out.join(" ")
    } else {
        header.to_string()
    }
}

fn count_n(seq: &[u8]) -> u64 {
    seq.iter()
        .filter(|&&b| b == b'N' || b == b'n')
        .count() as u64
}

/// 纯流式合并：原始 pseudo FASTA + samtools consensus FASTA → 完整输出。
/// 保留原始记录顺序；consensus 缺失的记录以原序列补回；未匹配到原始记录
/// 的 consensus 条目视为错误（避免静默丢失/错位）。
pub fn merge_pseudo_fasta<R: BufRead, C: BufRead, W: Write>(
    orig: R,
    cons: C,
    out: &mut W,
) -> io::Result<PolishStats> {
    let mut polished: HashMap<String, Vec<u8>> = HashMap::new();
    let mut cons_stream = FastaStream::new(cons);
    while let Some((header, seq)) = cons_stream.next_record()? {
        let name = record_name(&header)?.to_string();
        if polished.insert(name.clone(), seq).is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("consensus FASTA 出现重复记录: {name}"),
            ));
        }
    }

    let mut stats = PolishStats::default();
    let mut seen: HashSet<String> = HashSet::new();
    let mut orig_stream = FastaStream::new(orig);
    while let Some((header, seq)) = orig_stream.next_record()? {
        let name = record_name(&header)?;
        if !seen.insert(name.to_string()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("原 pseudo FASTA 出现重复记录: {name}"),
            ));
        }
        stats.input_records += 1;
        stats.input_bp += seq.len() as u64;
        stats.input_n += count_n(&seq);
        let (out_header, out_seq) = match polished.remove(name) {
            Some(pseq) => {
                stats.polished_records += 1;
                (rewrite_length(&header, pseq.len()), pseq)
            }
            None => {
                stats.restored_records += 1;
                (header, seq)
            }
        };
        writeln!(out, ">{out_header}")?;
        for chunk in out_seq.chunks(80) {
            out.write_all(chunk)?;
            out.write_all(b"\n")?;
        }
        stats.output_bp += out_seq.len() as u64;
        stats.output_n += count_n(&out_seq);
    }
    if !polished.is_empty() {
        let first = polished.keys().next().cloned().unwrap_or_default();
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "samtools consensus 输出含 {} 条原 pseudo 不存在的记录（例如 {first}）",
                polished.len()
            ),
        ));
    }
    if stats.input_records == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "原 pseudo FASTA 为空",
        ));
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merge_restores_omitted_records_and_updates_length_header() {
        let orig = b">PSEUDO_CHR1 mode=chrom ref=X regions=2 length=8 pad=1\n\
                     ACGTACGT\n\
                     >PSEUDO_CHR2 mode=chrom ref=Y regions=1 length=4 pad=1\n\
                     TTTT\n";
        // CHR1 共识中多了一个插入碱基（长度 9），CHR2 无 reads 被省略。
        let cons = b">PSEUDO_CHR1\n\
                     ACGTGACGT\n";
        let mut out = Vec::new();
        let st = merge_pseudo_fasta(&orig[..], &cons[..], &mut out).unwrap();
        assert_eq!(st.input_records, 2);
        assert_eq!(st.polished_records, 1);
        assert_eq!(st.restored_records, 1);
        assert_eq!(st.input_bp, 12);
        assert_eq!(st.output_bp, 13);
        assert_eq!(st.input_n, 0);
        assert_eq!(st.output_n, 0);
        let text = String::from_utf8(out).unwrap();
        assert!(text.starts_with(
            ">PSEUDO_CHR1 mode=chrom ref=X regions=2 length=9 pad=1\nACGTGACGT\n"
        ));
        assert!(text.contains(
            ">PSEUDO_CHR2 mode=chrom ref=Y regions=1 length=4 pad=1\nTTTT\n"
        ));
        // 保留原记录顺序。
        assert!(text.find("PSEUDO_CHR1").unwrap() < text.find("PSEUDO_CHR2").unwrap());
    }

    #[test]
    fn merge_rejects_unknown_consensus_record() {
        let orig = b">PSEUDO_CHR1 mode=chrom length=4 pad=0\nACGT\n";
        let cons = b">PSEUDO_UNKNOWN\nACGT\n";
        let mut out = Vec::new();
        assert!(merge_pseudo_fasta(&orig[..], &cons[..], &mut out).is_err());
    }

    #[test]
    fn rewrite_length_handles_missing_token() {
        assert_eq!(rewrite_length("PSEUDO_X length=12 pad=3", 13), "PSEUDO_X length=13 pad=3");
        assert_eq!(rewrite_length("PSEUDO_X", 13), "PSEUDO_X");
    }

    #[test]
    fn count_n_is_case_insensitive() {
        assert_eq!(count_n(b"ACGTNnNN"), 4);
    }

    #[test]
    fn aligner_parse_roundtrip() {
        assert_eq!(PolishAligner::parse("minimap2"), Some(PolishAligner::Minimap2));
        assert_eq!(PolishAligner::parse("minibwa"), Some(PolishAligner::Minibwa));
        assert_eq!(PolishAligner::parse("wfmash"), None);
        assert_eq!(PolishAligner::Minimap2.as_str(), "minimap2");
        assert_eq!(PolishAligner::Minibwa.as_str(), "minibwa");
    }
}

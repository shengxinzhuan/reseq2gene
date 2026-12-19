//! `dupscan --backend jcvi`：外部共线性后端（子进程，同一 TSV 契约）。
//!
//! 分工：
//! - **LAST**（jcvi conda 环境自带）做 CDS all-vs-all：`lastdb` +
//!   `lastal -u 0 -i3G -f BlastTab`（与 jcvi `catalog ortholog` 内部同一组
//!   参数，但绕开其 P98 anchor 过滤——串联拷贝间常 <98%，该过滤会清零）；
//! - **jcvi `catalog tandem`**（MCScan 式邻近并组，`--tandem_Nmax` 按注释
//!   行序的基因秩距离）做分组判定，产每行一个家族；
//! - **本项目**负责：安全基因 id 映射（防 jcvi 转录本后缀剥离的 KeyError）、
//!   LAST 注释头剥离（jcvi `tandem` 不认 `#` 行，1.6.6 上游 bug）、
//!   tandem/proximal 坐标分类、min_sim（复用内部 MinHash 签名，按坐标
//!   相邻对取最小——jcvi 不导出逐边相似度），以及 TSV 契约输出。
//!
//! 与 internal 后端的语义差：窗口是"注释秩距离 N"（可跨大坐标间隙）而非
//! window_bp；相似度门是比对 evalue + hitlen ≥ min(体长)×P%，对远旁系更
//! 宽容、对短保守块共用更敏感。`catalog tandem` self 模式强制同染色体
//! 连边，与单 seqid 契约天然一致。

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use rayon::prelude::*;

use reseq_common::error::CommonError;

use crate::dupscan::{
    build_gene_table, bottom_push, jac, mix64, DupClass, DupGroup, DupParams, DupStats,
};
use crate::protein::Cds;
use crate::target::RefRecord;

#[derive(Debug, Clone)]
pub struct JcviParams {
    /// python 解释器（其同级 bin 目录会前置到子进程 PATH，拿到 lastdb/lastal）
    pub python: String,
    /// 工作目录（默认临时目录；结束后清理，除非 keep_work）
    pub workdir: Option<PathBuf>,
    /// jcvi --tandem_Nmax：注释行序的基因秩距离窗口
    pub nmax: usize,
    /// jcvi --percent_overlap：比对长度 ≥ min(两体长)×P%
    pub percent_overlap: u32,
    /// 比对 evalue 上限（字符串透传，如 "1e-5"）
    pub evalue: String,
    /// 保留中间产物目录（调试）
    pub keep_work: bool,
    /// 内部签名参数（仅用于补 min_sim 与 tandem_bp 分类）
    pub sim: DupParams,
    /// lastal 线程数
    pub threads: usize,
}

impl Default for JcviParams {
    fn default() -> Self {
        Self {
            python: "python3".into(),
            workdir: None,
            nmax: 10,
            percent_overlap: 10,
            evalue: "0.01".into(),
            keep_work: false,
            sim: DupParams::default(),
            threads: 1,
        }
    }
}

/// conda env 的 bin 目录（python 可执行文件所在目录）；裸名解释 → None。
pub(crate) fn env_bin_dir(python: &str) -> Option<PathBuf> {
    let p = Path::new(python);
    let parent = p.parent()?;
    if parent.as_os_str().is_empty() {
        return None; // 裸 "python3"：用现有 PATH
    }
    Some(parent.to_path_buf())
}

/// 可执行文件定位：env bin 优先，再查 PATH。
pub(crate) fn resolve_bin(cmd: &str, python: &str) -> Option<PathBuf> {
    let pb = Path::new(cmd);
    if pb.parent().map(|p| !p.as_os_str().is_empty()).unwrap_or(false) {
        return Some(pb.to_path_buf());
    }
    let mut cands: Vec<PathBuf> = Vec::new();
    if let Some(dir) = env_bin_dir(python) {
        cands.push(dir.join(cmd));
    }
    if let Some(path) = std::env::var_os("PATH") {
        cands.extend(std::env::split_paths(&path).map(|d| d.join(cmd)));
    }
    cands.into_iter().find(|p| p.is_file())
}

/// 跑一次子进程（cwd=wd，PATH 前置 env bin）。返回 (退出码, stdout, stderr)。
pub(crate) fn run(cmd: &str, args: &[&str], wd: &Path, python: &str) -> Result<(i32, String, String), CommonError> {
    let resolved = resolve_bin(cmd, python).ok_or_else(|| {
        CommonError::Param(format!(
            "找不到 {cmd}（--jcvi-python/--pan-python 需指向 conda env 的 python，其同级 bin 需有 lastdb/lastal）"
        ))
    })?;
    let mut c = Command::new(&resolved);
    c.args(args).current_dir(wd);
    if let Some(dir) = env_bin_dir(python) {
        let old = std::env::var("PATH").unwrap_or_default();
        c.env("PATH", format!("{}:{}", dir.display(), old));
    }
    let out = c
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .map_err(|e| CommonError::Param(format!("子进程 {} 启动失败: {e}", resolved.display())))?;
    Ok((
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    ))
}

/// 解析 fam.txt（`catalog tandem` 输出：每行逗号分隔的安全 id）→ 基因表下标组。
/// 未知 id 的行整行丢弃并计数；成员去重后 <2 丢弃。
pub(crate) fn parse_families(
    text: &str,
    id2gene: &HashMap<String, usize>,
    unknown: &mut usize,
) -> Vec<Vec<usize>> {
    let mut fams: Vec<Vec<usize>> = Vec::new();
    for line in text.lines() {
        let mut idxs: Vec<usize> = Vec::new();
        let mut bad = false;
        for tok in line.split(',').map(|s| s.trim()).filter(|s| !s.is_empty()) {
            match id2gene.get(tok) {
                Some(&i) => idxs.push(i),
                None => {
                    *unknown += 1;
                    bad = true;
                    break;
                }
            }
        }
        if bad {
            continue;
        }
        idxs.sort_unstable();
        idxs.dedup();
        if idxs.len() >= 2 {
            fams.push(idxs);
        }
    }
    fams
}

fn ivals_hull(ivals: &[(i64, i64)]) -> (i64, i64) {
    let lo = ivals.iter().map(|v| v.0).min().unwrap_or(0);
    let hi = ivals.iter().map(|v| v.1).max().unwrap_or(0);
    (lo, hi)
}

fn tail(s: &str) -> String {
    s.trim().lines().rev().take(6).collect::<Vec<_>>().join(" | ")
}

static DUPJCV_WORKDIR_SEQ: AtomicU64 = AtomicU64::new(0);

/// 在 caller/base 下创建唯一 workdir；只删除这个子目录，绝不删除 caller 根目录。
pub(crate) fn fresh_workdir(base: &Path, prefix: &str) -> std::io::Result<PathBuf> {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let seq = DUPJCV_WORKDIR_SEQ.fetch_add(1, Ordering::Relaxed);
    let dir = base.join(format!("{prefix}_{}_{}_{}", std::process::id(), nanos, seq));
    std::fs::create_dir_all(&dir)?;
    Ok(dir)
}

fn cleanup_wd(wd: &Path, keep: bool) {
    if !keep {
        let _ = std::fs::remove_dir_all(wd);
    }
}

/// 主入口：refs + CDS → gang 列表 + 统计（members = CDS parent 原名；
/// 之后与 internal 路径共用 `resolve_members_to_genes` / `write_groups`）。
pub fn scan_jcvi(
    refs: &[RefRecord],
    cds: &[Cds],
    p: &JcviParams,
) -> Result<(Vec<DupGroup>, DupStats), CommonError> {
    let mut st = DupStats::default();
    let genes = build_gene_table(refs, cds);
    st.genes = genes.len();

    let base = match &p.workdir {
        Some(w) => w.clone(),
        None => std::env::temp_dir(),
    };
    let wd = fresh_workdir(&base, "reseq-dupjcvi")?;

    // ---- 1. 比对输入：基因 = CDS 串联，安全 id（无点/空白，防后缀剥离歧义） ----
    let mut fa = String::new();
    let mut bed_rows: Vec<(usize, i64, i64, String)> = Vec::new(); // (ref_idx, lo, hi, safe)
    let mut id2gene: HashMap<String, usize> = HashMap::new();
    for (gi, (_name, ri, ivals)) in genes.iter().enumerate() {
        let total: i64 = ivals.iter().map(|(s, e)| e - s).sum();
        if total <= 0 {
            continue;
        }
        let safe = format!("rsg{gi:06}");
        let (lo, hi) = ivals_hull(ivals);
        bed_rows.push((*ri, lo, hi, safe.clone()));
        id2gene.insert(safe, gi);
        fa.push_str(&format!(">rsg{gi:06}\n"));
        let seq = &refs[*ri].seq;
        for &(s, e) in ivals {
            fa.push_str(std::str::from_utf8(&seq[s as usize..e as usize]).unwrap_or(""));
            fa.push('\n');
        }
    }
    if id2gene.len() < 2 {
        cleanup_wd(&wd, p.keep_work);
        return Ok((Vec::new(), st));
    }
    // bed 按 (染色体输入序, 起点) 排——catalog tandem 用行序做秩距离
    bed_rows.sort_by_key(|(ri, lo, _, safe)| (*ri, *lo, safe.clone()));
    let mut bed = String::new();
    for (ri, lo, hi, safe) in &bed_rows {
        bed.push_str(&format!(
            "{}\t{}\t{}\t{}\t0\t+\n",
            refs[*ri].accession, lo, hi, safe
        ));
    }
    std::fs::write(wd.join("genes.fa"), &fa)?;
    std::fs::write(wd.join("genes.bed"), &bed)?;

    // ---- 2. LAST all-vs-all（jcvi ortholog 同款参数；BlastTab 带 # 头） ----
    let (rc, _o, e) = run("lastdb", &["reseq", "genes.fa"], &wd, &p.python)?;
    if rc != 0 {
        return Err(CommonError::Param(format!("lastdb 失败(rc={rc}): {}", tail(&e))));
    }
    let th = p.threads.max(1).to_string();
    let (rc, last_out, e) = run(
        "lastal",
        &["-u", "0", "-i3G", "-f", "BlastTab", "-P", &th, "reseq", "genes.fa"],
        &wd,
        &p.python,
    )?;
    if rc != 0 {
        return Err(CommonError::Param(format!("lastal 失败(rc={rc}): {}", tail(&e))));
    }
    // jcvi catalog tandem 不认 '#' 注释头（1.6.6 上游 bug）→ 剥掉后喂它；
    // 只保留字段数 ≥ 12 的比对行，环境噪声行不进比对表
    let selftsv: String = last_out
        .lines()
        .filter(|l| l.starts_with("rsg") && l.split('\t').count() >= 12)
        .map(|l| l.to_string() + "\n")
        .collect();
    if selftsv.is_empty() {
        cleanup_wd(&wd, p.keep_work);
        return Ok((Vec::new(), st));
    }
    std::fs::write(wd.join("self.tsv"), &selftsv)?;

    // ---- 3. jcvi catalog tandem：MCScan 式邻近并组 ----
    let nmax = format!("--tandem_Nmax={}", p.nmax);
    let pov = format!("--percent_overlap={}", p.percent_overlap);
    let ev = format!("--evalue={}", p.evalue);
    let fam_path = wd.join("fam.txt");
    let out_flag = format!("--outfile={}", fam_path.display());
    let _ = std::fs::remove_file(&fam_path);
    let (rc, _o, e) = run(
        &p.python,
        &[
            "-m",
            "jcvi.compara.catalog",
            "tandem",
            "self.tsv",
            "genes.fa",
            "genes.bed",
            &nmax,
            &pov,
            &ev,
            &out_flag,
        ],
        &wd,
        &p.python,
    )?;
    let fam_txt = match std::fs::read_to_string(&fam_path) {
        Ok(t) => t,
        Err(_) => {
            // 零家族时 jcvi tandem 在 max([]) 上抛 ValueError（上游缺陷）：
            // 有该 traceback 且无输出 = 没有结果，不是环境错误
            if rc != 0 && e.contains("max() arg is an empty sequence") {
                String::new()
            } else {
                cleanup_wd(&wd, p.keep_work);
                return Err(CommonError::Param(format!(
                    "jcvi catalog tandem 失败(rc={rc}): {}",
                    tail(&e)
                )));
            }
        }
    };

    // ---- 4. 家族 → DupGroup：坐标排序、seqid 分段核验、min_sim（内部签名） ----
    let mut unknown = 0usize;
    let fams = parse_families(&fam_txt, &id2gene, &mut unknown);
    st.jcvi_families = fams.len();
    st.jcvi_unknown_ids = unknown;

    // 成员签名（内部 MinHash 参数；并行）
    let k = p.sim.k;
    let sig_map: HashMap<usize, Vec<u64>> = (0..genes.len())
        .into_par_iter()
        .filter(|&gi| {
            let total: i64 = genes[gi].2.iter().map(|(s, e)| e - s).sum();
            total >= k as i64
        })
        .map(|gi| {
            let mut vals: Vec<u64> = Vec::with_capacity(p.sim.sketch + 1);
            for &(s, e) in &genes[gi].2 {
                let seq = &refs[genes[gi].1].seq[s as usize..e as usize];
                reseq_kmer::kmer::for_each_kmer(seq, k, |code| {
                    bottom_push(&mut vals, p.sim.sketch, mix64(code));
                });
            }
            (gi, vals)
        })
        .filter(|(_, v)| !v.is_empty())
        .collect();

    let mut groups: Vec<DupGroup> = Vec::new();
    for fam in fams {
        // self 模式保证连边同染色体；防御性按 seqid 分段（跨段 = 环境差异，分而不并）
        let mut fam = fam;
        fam.sort_by_key(|&gi| (genes[gi].1, ivals_hull(&genes[gi].2).0));
        let mut cs = 0usize;
        while cs < fam.len() {
            let ri = genes[fam[cs]].1;
            let mut end = cs + 1;
            while end < fam.len() && genes[fam[end]].1 == ri {
                end += 1;
            }
            if end - cs >= 2 {
                let mut sorted: Vec<usize> = fam[cs..end].to_vec();
                sorted.sort_by_key(|&gi| ivals_hull(&genes[gi].2).0);
                let mut msim = 1.0f64;
                let mut gap_max = 0i64;
                for w in sorted.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    gap_max = gap_max.max(ivals_hull(&genes[b].2).0 - ivals_hull(&genes[a].2).0);
                    let ms = match (sig_map.get(&a), sig_map.get(&b)) {
                        (Some(x), Some(y)) => jac(x, y),
                        _ => 0.0, // 签名不可用（太短）→ 记最弱证据
                    };
                    msim = msim.min(ms);
                }
                let lo = sorted.iter().map(|&gi| ivals_hull(&genes[gi].2).0).min().unwrap();
                let hi = sorted.iter().map(|&gi| ivals_hull(&genes[gi].2).1).max().unwrap();
                groups.push(DupGroup {
                    id: 0,
                    seqid: refs[ri].accession.clone(),
                    lo,
                    hi,
                    class: if gap_max <= p.sim.tandem_bp {
                        DupClass::Tandem
                    } else {
                        DupClass::Proximal
                    },
                    members: sorted.iter().map(|&gi| genes[gi].0.clone()).collect(),
                    min_sim: msim,
                });
            }
            cs = end;
        }
    }
    // 确定性：全键排序 + 重编号（与 internal 后端一致）
    groups.sort_by(|a, b| {
        (&a.seqid, a.lo, a.hi, a.members.first().map(String::as_str))
            .cmp(&(&b.seqid, b.lo, b.hi, b.members.first().map(String::as_str)))
    });
    for (i, g) in groups.iter_mut().enumerate() {
        g.id = i;
    }
    st.edges = groups.iter().map(|g| g.members.len() - 1).sum();
    st.groups = groups.len();
    st.tandem_groups = groups.iter().filter(|g| g.class == DupClass::Tandem).count();
    st.proximal_groups = groups.len() - st.tandem_groups;
    st.grouped_genes = groups.iter().map(|g| g.members.len()).sum();
    cleanup_wd(&wd, p.keep_work);
    Ok((groups, st))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_families_maps_and_dedups() {
        let id2gene: HashMap<String, usize> =
            [("rsg000000", 0usize), ("rsg000001", 1), ("rsg000002", 2)]
                .into_iter()
                .map(|(k, v)| (k.to_string(), v))
                .collect();
        let mut unknown = 0usize;
        let fams = parse_families(
            "rsg000002,rsg000000\nrsg000001,rsg000001\nrsg999999,rsg000000\n",
            &id2gene,
            &mut unknown,
        );
        // 单成员去重行丢弃；未知 id 行整行丢弃并计数
        assert_eq!(fams, vec![vec![0usize, 2usize]]);
        assert_eq!(unknown, 1);
    }

    #[test]
    fn env_bin_dir_ignores_bare_python() {
        assert_eq!(env_bin_dir("python3"), None);
        let d = env_bin_dir("/opt/conda/envs/jcvi/bin/python").unwrap();
        assert_eq!(d, PathBuf::from("/opt/conda/envs/jcvi/bin"));
    }

    #[test]
    fn tail_keeps_last_lines() {
        let s = "a\nb\nc\nd\ne\nf\ng\n";
        assert_eq!(tail(s), "g | f | e | d | c | b");
    }

    /// 环境门控集成测试：RESEQ2GENE_JCVI_PY 指向带 jcvi+last 的 python 时，
    /// jcvi 后端在 3 拷贝串联夹具上应与 internal 后端判定一致。
    #[test]
    fn jcvi_backend_fixture_matches_internal() {
        let Some(py) = std::env::var_os("RESEQ2GENE_JCVI_PY") else {
            eprintln!("skip: RESEQ2GENE_JCVI_PY 未设置（jcvi 集成测试需要 conda env）");
            return;
        };
        let py = py.to_string_lossy().into_owned();
        // 夹具同 dupscan::tests::tandem_setup：3×2kb 拷贝（2% 分歧）+ 单例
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
        fn mutate(s: &mut [u8], rate: f64, seed: u64) {
            let mut r = lcg(seed);
            for b in s.iter_mut() {
                if (r() as f64 / (1u64 << 31) as f64) < rate {
                    *b = b"ACGT"[r() as usize % 4];
                }
            }
        }
        let a = rand_seq(2000, 101);
        let mut b = a.clone();
        mutate(&mut b, 0.02, 102);
        let mut c = a.clone();
        mutate(&mut c, 0.02, 103);
        let uniq = rand_seq(1500, 200);
        let mut seq: Vec<u8> = vec![b'N'; 500];
        seq.extend(a.iter());
        seq.extend(rand_seq(1000, 300));
        seq.extend(b.iter());
        seq.extend(rand_seq(1000, 301));
        seq.extend(c.iter());
        seq.extend(rand_seq(2500, 302));
        seq.extend(uniq.iter());
        let refs = vec![RefRecord { accession: "chr1".into(), seq }];
        let mk = |s: i64, e: i64, parent: &str| Cds {
            seqid: "chr1".into(),
            start: s,
            end: e,
            minus: false,
            phase: 0,
            parent: parent.into(),
        };
        let cds = vec![
            mk(500, 2500, "geneA"),
            mk(3500, 5500, "geneB"),
            mk(6500, 8500, "geneC"),
            mk(10500, 12000, "geneD"),
        ];
        let (gi, _) = crate::dupscan::scan(&refs, &cds, &DupParams::default());
        let wd = std::env::temp_dir().join(format!("dupjcvi_it_{}", std::process::id()));
        let mut jp = JcviParams::default();
        jp.python = py;
        jp.workdir = Some(wd.clone());
        jp.threads = 2;
        let (gj, stj) = scan_jcvi(&refs, &cds, &jp).expect("jcvi 后端执行失败");
        assert_eq!(gj.len(), 1, "jcvi 应判出恰好一个 gang: {gj:?}");
        assert_eq!(gj[0].members, vec!["geneA", "geneB", "geneC"]);
        assert_eq!(gj[0].class, gi[0].class, "class 应与 internal 一致");
        assert_eq!(gj[0].lo, gi[0].lo);
        assert_eq!(gj[0].hi, gi[0].hi);
        assert_eq!(stj.jcvi_families, 1);
        assert_eq!(stj.jcvi_unknown_ids, 0);
        assert!(!wd.exists(), "keep_work=false 应清理工作目录");
    }
}

//! 第二步：训练样本特异 Augustus 模型并预测伪基因组。
//!
//! 具体流程（保守训练基因筛选、CDS 映射、ORF 完整性过滤、autoAugTrain、
//! 按 pseudo record 并行 augustus、GFF3 合并）由内置的
//! `scripts/predict_genes.py` 完成。这里负责：
//!   1. 从 assembly 输出解析 pseudo FASTA / manifest / 默认 outdir；
//!   2. 预检 conda 环境（augustus、gffread、AUGUSTUS config）；
//!   3. 把脚本写到 outdir 并透传参数执行。

use std::env;
use std::error::Error;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use crate::args::PredictConfig;

const PREDICT_SCRIPT: &str = include_str!("../../../scripts/predict_genes.py");

struct Resolved {
    pseudo: PathBuf,
    manifest: PathBuf,
    outdir: PathBuf,
}

fn fail(msg: impl Into<String>) -> Box<dyn Error> {
    msg.into().into()
}

/// 在 PATH 中查找可执行文件。
fn bin_in_path(name: &str) -> bool {
    use std::os::unix::fs::PermissionsExt;
    env::var_os("PATH")
        .map(|paths| {
            env::split_paths(&paths).any(|dir| {
                let p = dir.join(name);
                p.is_file()
                    && fs::metadata(&p)
                        .map(|m| m.permissions().mode() & 0o111 != 0)
                        .unwrap_or(false)
            })
        })
        .unwrap_or(false)
}

fn resolve(p: &PredictConfig) -> Result<Resolved, Box<dyn Error>> {
    let mut pseudo = p.pseudo.clone();
    let mut manifest = p.manifest.clone();
    let mut outdir = p.outdir.clone();

    if let Some(asm) = &p.assembly {
        let slash_dir = asm.to_string_lossy().ends_with('/');
        if asm.is_dir() || slash_dir {
            if !asm.exists() {
                return Err(fail(format!("assembly 输出目录不存在: {}", asm.display())));
            }
            let bases = ["reseq", "reseq2gene"];
            if pseudo.is_none() {
                pseudo = bases
                    .iter()
                    .map(|b| asm.join(format!("{b}.target_pseudo.fa")))
                    .find(|c| c.is_file());
            }
            if manifest.is_none() {
                manifest = bases
                    .iter()
                    .map(|b| asm.join(format!("{b}.target_gene_manifest.tsv")))
                    .find(|c| c.is_file());
            }
            if outdir.is_none() {
                outdir = Some(asm.join("predict"));
            }
        } else {
            let s = asm.to_string_lossy();
            if s.ends_with(".target_pseudo.fa") {
                if pseudo.is_none() {
                    pseudo = Some(asm.clone());
                }
                if manifest.is_none() {
                    manifest = Some(PathBuf::from(format!(
                        "{}.target_gene_manifest.tsv",
                        s.trim_end_matches(".target_pseudo.fa")
                    )));
                }
            } else {
                if pseudo.is_none() {
                    pseudo = Some(PathBuf::from(format!("{s}.target_pseudo.fa")));
                }
                if manifest.is_none() {
                    manifest =
                        Some(PathBuf::from(format!("{s}.target_gene_manifest.tsv")));
                }
            }
            if outdir.is_none() {
                outdir = Some(PathBuf::from(format!("{s}_predict")));
            }
        }
    }

    let pseudo = pseudo.ok_or_else(|| {
        fail(
            "找不到伪基因组（*.target_pseudo.fa）；请确认 assembly 输出路径，\
             或用 --pseudo 显式指定",
        )
    })?;
    let manifest = manifest.ok_or_else(|| {
        fail(
            "找不到 target_gene_manifest.tsv；请确认 assembly 阶段提供了 --ref/--gff，\
             或用 --manifest 显式指定",
        )
    })?;
    let outdir = outdir.unwrap_or_else(|| PathBuf::from("reseq2gene_predict"));

    for (label, path) in [("伪基因组", &pseudo), ("manifest", &manifest)] {
        if !path.is_file() {
            return Err(fail(format!("{label}不存在: {}", path.display())));
        }
    }
    Ok(Resolved {
        pseudo,
        manifest,
        outdir,
    })
}

/// 预检：predict_genes.py 需要 augustus / gffread / conda 的 Augustus config。
fn preflight() -> Result<(), Box<dyn Error>> {
    let config_src = env::var_os("AUGUSTUS_CONFIG_PATH")
        .map(PathBuf::from)
        .filter(|p| p.is_dir())
        .or_else(|| {
            env::var_os("CONDA_PREFIX")
                .map(|p| PathBuf::from(p).join("config"))
                .filter(|p| p.is_dir())
        });
    if config_src.is_none() {
        return Err(fail(
            "找不到 Augustus config：请先 `conda activate reseq-predict`，\
             或设置 AUGUSTUS_CONFIG_PATH 指向 Augustus 的 config 目录",
        ));
    }
    for tool in ["augustus", "gffread", "autoAugTrain.pl"] {
        if !bin_in_path(tool) {
            return Err(fail(format!(
                "PATH 中找不到 {tool}；请 `conda activate reseq-predict` 后再运行 predict"
            )));
        }
    }
    Ok(())
}

fn python_cmd(p: &PredictConfig) -> PathBuf {
    p.python
        .clone()
        .or_else(|| env::var_os("RESEQ2GENE_PYTHON").map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("python3"))
}

pub fn run(p: PredictConfig) -> Result<(), Box<dyn Error>> {
    let r = resolve(&p)?;
    let ref_gff = p
        .ref_gff
        .clone()
        .ok_or_else(|| fail("predict 需要 --ref-gff（参考 GFF3/GTF）"))?;
    if !ref_gff.is_file() {
        return Err(fail(format!("参考 GFF 不存在: {}", ref_gff.display())));
    }
    preflight()?;

    fs::create_dir_all(&r.outdir)?;
    let script = r.outdir.join("predict_genes.py");
    // 脚本随二进制内置；只有内容变化时才重写。
    let need_write = fs::read_to_string(&script)
        .map(|old| old != PREDICT_SCRIPT)
        .unwrap_or(true);
    if need_write {
        fs::write(&script, PREDICT_SCRIPT)?;
    }

    eprintln!(
        "[reseq2gene] predict: pseudo={} manifest={} ref-gff={} outdir={}",
        r.pseudo.display(),
        r.manifest.display(),
        ref_gff.display(),
        r.outdir.display()
    );

    let py = python_cmd(&p);
    let mut cmd = Command::new(&py);
    cmd.arg(&script)
        .arg("--pseudo")
        .arg(&r.pseudo)
        .arg("--ref-gff")
        .arg(&ref_gff)
        .arg("--manifest")
        .arg(&r.manifest)
        .arg("--outdir")
        .arg(&r.outdir)
        .arg("--species")
        .arg(&p.species)
        .arg("--threads")
        .arg(p.threads.to_string())
        .arg("--max-genes")
        .arg(p.max_genes.to_string())
        .arg("--min-covered")
        .arg(p.min_covered.to_string())
        .arg("--min-identity")
        .arg(p.min_identity.to_string())
        .arg("--min-gene-len")
        .arg(p.min_gene_len.to_string())
        .arg("--min-placements")
        .arg(p.min_placements.to_string())
        .arg("--pad")
        .arg(p.pad.to_string())
        .arg("--min-protein-aa")
        .arg(p.min_protein_aa.to_string());
    if p.allow_pe_only {
        cmd.arg("--allow-pe-only");
    }
    if p.no_orf_filter {
        cmd.arg("--no-orf-filter");
    }
    if p.force {
        cmd.arg("--force");
    }
    if p.skip_train {
        cmd.arg("--skip-train");
    }
    if p.skip_predict {
        cmd.arg("--skip-predict");
    }

    cmd.stdin(Stdio::null())
        .stdout(Stdio::inherit())
        .stderr(Stdio::inherit());

    let status = cmd
        .status()
        .map_err(|e| fail(format!("无法启动 Python（{}）: {e}", py.display())))?;
    if !status.success() {
        return Err(fail(format!(
            "predict 失败（退出码 {:?}）；日志见 {}",
            status.code(),
            r.outdir.join("run.log").display()
        )));
    }

    let gff = r.outdir.join("predictions.gff3");
    if gff.is_file() {
        eprintln!("[reseq2gene] predict 完成: {}", gff.display());
    } else if !p.skip_predict {
        return Err(fail(format!(
            "predict 进程成功退出，但未找到 {}",
            gff.display()
        )));
    }
    Ok(())
}

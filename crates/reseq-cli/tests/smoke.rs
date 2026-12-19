//! CLI 冒烟测试：无重复随机序列应拼成单条 contig，且 memory / bucket 两条
//! 计数后端输出严格一致。

use std::path::PathBuf;
use std::process::Command;

fn tmp_dir(tag: &str) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let d = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../target/test-tmp")
        .join(format!(
            "reseq_smoke_{}_{}_{}",
            std::process::id(),
            nanos,
            tag
        ));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// 写一条 6 kb 无重复随机序列（LCG，确定性）。
fn write_ref(path: &PathBuf, len: usize) {
    let mut x = 0x2545F4914F6CDD1Du64;
    let mut seq = String::with_capacity(len + len / 60 + 2);
    for _ in 0..len {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        seq.push(b"ACGT"[((x >> 33) & 3) as usize] as char);
    }
    let mut out = String::from(">smoke\n");
    for chunk in seq.as_bytes().chunks(60) {
        out.push_str(std::str::from_utf8(chunk).unwrap());
        out.push('\n');
    }
    std::fs::write(path, out).unwrap();
}

fn read_contigs(path: &PathBuf) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut out = Vec::new();
    let mut cur = String::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            if !cur.is_empty() {
                out.push(std::mem::take(&mut cur));
            }
            assert!(h.starts_with("NODE_"), "unexpected header: {h}");
        } else {
            cur.push_str(line.trim());
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn run(backend: &str, dir: &std::path::Path, out: &std::path::Path) {
    // 内部最小路径：不经过对外 assembly 子命令，也不提供参考（只验证计数/contig 构建）。
    let status = Command::new(env!("CARGO_BIN_EXE_reseq2gene"))
        .args([
            "--single",
            dir.join("ref.fa").to_str().unwrap(),
            "--seq-type",
            "fa",
            "--k",
            "21",
            "--min-cov",
            "1",
            "--cpu",
            "2",
            "--count-backend",
            backend,
            "--bucket-bits",
            "5",
            "-o",
            out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status.success(), "reseq failed for backend={backend}");
}

#[test]
fn smoke_single_contig_and_backend_equivalence() {
    let dir = tmp_dir("e2e");
    write_ref(&dir.join("ref.fa"), 6000);

    let out_mem = dir.join("mem");
    let out_bucket = dir.join("bucket");
    run("memory", &dir, &out_mem);
    run("bucket", &dir, &out_bucket);

    let mem = read_contigs(&PathBuf::from(format!("{}.contigs.fa", out_mem.display())));
    let bucket = read_contigs(&PathBuf::from(format!(
        "{}.contigs.fa",
        out_bucket.display()
    )));

    let total: usize = mem.iter().map(|s| s.len()).sum();
    assert!(
        total >= 5900,
        "expected ~6000 assembled bases, got {total} in {} contigs",
        mem.len()
    );
    assert_eq!(mem.len(), 1, "repeat-free 6 kb should yield one contig");
    assert_eq!(mem, bucket, "bucket backend must match memory backend");

    // 统计文件存在且给出 N50
    let json =
        std::fs::read_to_string(format!("{}.assembly_stats.json", out_mem.display())).unwrap();
    assert!(json.contains("\"n50\""));
    assert!(json.contains("\"num_contigs\": 1"));

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn smoke_target_extraction() {
    let dir = tmp_dir("target");
    write_ref(&dir.join("ref.fa"), 6000);
    std::fs::write(
        dir.join("genes.gff3"),
        concat!(
            "##gff-version 3\n",
            "smoke\tsmoke\tgene\t1001\t2000\t.\t+\t.\tID=g1;Name=G1\n",
            "smoke\tsmoke\tCDS\t1001\t2000\t.\t+\t0\tID=c1;Parent=g1\n"
        ),
    )
    .unwrap();

    let out = dir.join("out");
    let status = Command::new(env!("CARGO_BIN_EXE_reseq2gene"))
        .arg("assembly")
        .args([
            "--single",
            dir.join("ref.fa").to_str().unwrap(),
            "--seq-type",
            "fa",
            "--k",
            "21",
            "--min-cov",
            "1",
            "--no-scaffold",
            "--no-spliced",
            "--cpu",
            "2",
            "--ref",
            dir.join("ref.fa").to_str().unwrap(),
            "--gff",
            dir.join("genes.gff3").to_str().unwrap(),
            "--flank",
            "300",
            "-o",
            out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status.success(), "target extraction failed");

    let regions = std::fs::read_to_string(format!("{}.target_regions.fa", out.display())).unwrap();
    assert!(regions.starts_with(">TARGET_1 "), "{regions}");
    assert!(regions.contains("genes=1"));
    let seq_len = regions
        .lines()
        .skip(1)
        .map(|l| l.trim().len())
        .sum::<usize>();
    assert_eq!(seq_len, 300 + 1000 + 300, "region = gene ± flank");

    let genes = std::fs::read_to_string(format!("{}.target_genes.fa", out.display())).unwrap();
    assert!(genes.starts_with(">G1 "), "{genes}");
    let body = genes.lines().skip(1).map(|l| l.trim().len()).sum::<usize>();
    assert_eq!(body, 1000);

    let summary =
        std::fs::read_to_string(format!("{}.target_summary.json", out.display())).unwrap();
    assert!(summary.contains("\"num_regions\": 1"));
    assert!(summary.contains("\"dna_placements\": 1"), "{summary}");

    // 伪染色体：参考长度 6000 + 前后各 1000 N；GFF 基因坐标 = 参考坐标 + 1000
    let pseudo = std::fs::read_to_string(format!("{}.target_pseudo.fa", out.display())).unwrap();
    assert!(pseudo.starts_with(">PSEUDO_smoke "), "{pseudo}");
    let plen = pseudo
        .lines()
        .skip(1)
        .map(|l| l.trim().len())
        .sum::<usize>();
    assert_eq!(plen, 6000 + 2000);
    let pgff = std::fs::read_to_string(format!("{}.target_pseudo.gff3", out.display())).unwrap();
    assert!(pgff.contains("\tgene\t2001\t3000\t"), "{pgff}");
    assert!(pgff.contains("status=full"), "{pgff}");
    assert!(pgff.contains("\tcontig\t"), "{pgff}");

    // --contigs 重分析：跳过组装，输出应与首次运行一致
    let out2 = dir.join("re");
    let status = Command::new(env!("CARGO_BIN_EXE_reseq2gene"))
        .arg("assembly")
        .args([
            "--contigs",
            format!("{}.contigs.fa", out.display()).as_str(),
            "--k",
            "21",
            "--ref",
            dir.join("ref.fa").to_str().unwrap(),
            "--gff",
            dir.join("genes.gff3").to_str().unwrap(),
            "--flank",
            "300",
            "--no-spliced",
            "--alt-pseudo",
            "-o",
            out2.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status.success(), "reanalyze failed");
    let regions2 =
        std::fs::read_to_string(format!("{}.target_regions.fa", out2.display())).unwrap();
    assert_eq!(
        regions, regions2,
        "reanalyze regions must match assembly run"
    );
    let pseudo2 = std::fs::read_to_string(format!("{}.target_pseudo.fa", out2.display())).unwrap();
    assert_eq!(pseudo, pseudo2, "reanalyze pseudo must match assembly run");

    // 等位清理产物（本数据无杂合位点，文件应为空表 + 空 FASTA）
    let purged = std::fs::read_to_string(format!("{}.target_purged.fa", out2.display())).unwrap();
    assert!(purged.is_empty(), "{purged}");
    let alleles =
        std::fs::read_to_string(format!("{}.target_alleles.tsv", out2.display())).unwrap();
    assert!(alleles.starts_with("region\tseqid\tgroup"), "{alleles}");
    let het = std::fs::read_to_string(format!("{}.target_het.tsv", out2.display())).unwrap();
    assert!(het.starts_with("region\tseqid\tref_pos"), "{het}");
    let alt = std::fs::read_to_string(format!("{}.target_pseudo_alt.fa", out2.display())).unwrap();
    assert!(alt.starts_with(">PSEUDO_ALT_smoke "), "{alt}");

    let _ = std::fs::remove_dir_all(&dir);
}

/// G3：默认开启下引擎预检必须在任何重活（连输入文件检查都在其后）之前炸；
/// 逃生口 --no-spliced 则完全不触引擎语义。
#[test]
fn spliced_default_on_preflight_fails_fast() {
    let dir = tmp_dir("preflight");
    let out = dir.join("out");
    let mk = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_reseq2gene"))
            .arg("assembly")
            .args(["nosuch.fq", "--ref", "nosuch.fa", "--gff", "nosuch.gff"])
            .args(extra)
            .args(["-o", out.to_str().unwrap()])
            .output()
            .unwrap()
    };
    let o1 = mk(&["--miniprot-bin", "/nonexistent/miniprot-for-sure"]);
    assert!(!o1.status.success(), "缺引擎必须硬报错（不降级）");
    let e1 = String::from_utf8_lossy(&o1.stderr);
    assert!(e1.contains("miniprot"), "{e1}");
    assert!(!e1.contains("输入文件"), "预检应早于输入检查:\n{e1}");
    let o2 = mk(&["--no-spliced"]);
    assert!(!o2.status.success());
    let e2 = String::from_utf8_lossy(&o2.stderr);
    assert!(
        e2.contains("输入文件不存在"),
        "逃生口应回到常规输入检查路径:\n{e2}"
    );
    assert!(!e2.contains("miniprot"), "{e2}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn coverage_peak_override_is_honored_in_log_and_stats() {
    let dir = tmp_dir("covpeak");
    write_ref(&dir.join("ref.fa"), 6000);
    let out = dir.join("out");
    let o = Command::new(env!("CARGO_BIN_EXE_reseq2gene"))
        .args([
            "--single",
            dir.join("ref.fa").to_str().unwrap(),
            "--seq-type",
            "fa",
            "--k",
            "21",
            "--min-cov",
            "1",
            "--cpu",
            "2",
            "--coverage-peak",
            "99",
            "-o",
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let stderr = String::from_utf8_lossy(&o.stderr);
    assert!(stderr.contains("用户指定"), "{stderr}");
    let json = std::fs::read_to_string(format!("{}.assembly_stats.json", out.display())).unwrap();
    assert!(json.contains("\"coverage_peak\": 99"), "{json}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn output_directory_contract_is_uniform() {
    let dir = tmp_dir("outdir");
    write_ref(&dir.join("ref.fa"), 6000);
    std::fs::write(
        dir.join("genes.gff3"),
        concat!(
            "##gff-version 3\n",
            "smoke\tsmoke\tgene\t1001\t2000\t.\t+\t.\tID=g1;Name=G1\n",
            "smoke\tsmoke\tCDS\t1001\t2000\t.\t+\t0\tID=c1;Parent=g1\n"
        ),
    )
    .unwrap();
    let run = |out: &str| {
        Command::new(env!("CARGO_BIN_EXE_reseq2gene"))
            .arg("assembly")
            .args([
                "--single",
                dir.join("ref.fa").to_str().unwrap(),
                "--seq-type",
                "fa",
                "--k",
                "21",
                "--min-cov",
                "1",
                "--no-scaffold",
                "--no-spliced",
                "--cpu",
                "2",
                "--ref",
                dir.join("ref.fa").to_str().unwrap(),
                "--gff",
                dir.join("genes.gff3").to_str().unwrap(),
                "--flank",
                "300",
                "-o",
                out,
            ])
            .status()
            .unwrap()
    };
    let existing = dir.join("existing");
    std::fs::create_dir_all(&existing).unwrap();
    assert!(run(existing.to_str().unwrap()).success());
    assert!(existing.join("reseq.target_regions.fa").exists());
    assert!(!PathBuf::from(format!("{}.target_regions.fa", existing.display())).exists());

    let trail = dir.join("trail");
    let trail_arg = format!("{}/", trail.display());
    assert!(run(&trail_arg).success());
    assert!(trail.join("reseq.target_regions.fa").exists());
    assert!(!trail.join(".target_regions.fa").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

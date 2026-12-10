//! 交付物输出：contigs FASTA（NODE_ 命名）、可选 GFA1、统计 JSON。

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::builder::revcomp_seq;
use crate::scaffold::Scaffold;
use crate::types::Unitig;

/// 按长度降序排序（输出顺序稳定、便于阅读 N50）。
pub fn sort_by_length_desc(unitigs: &mut [Unitig]) {
    unitigs.sort_by_key(|u| std::cmp::Reverse(u.seq.len()));
}

/// 写 contigs FASTA：`>NODE_n length=.. cov=.. min_cov=..`，序列 80 列折行。
pub fn write_fasta(path: &Path, unitigs: &[Unitig]) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    for (i, u) in unitigs.iter().enumerate() {
        writeln!(
            w,
            ">NODE_{} length={} cov={:.1} min_cov={}",
            i + 1,
            u.seq.len(),
            u.cov_mean,
            u.cov_min
        )?;
        for chunk in u.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

/// 写 scaffolds FASTA：`>SCAFFOLD_n length=.. pieces=.. gaps=.. gap_bases=.. support=..`
pub fn write_scaffolds(path: &Path, scaffolds: &[Scaffold]) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    for (i, sc) in scaffolds.iter().enumerate() {
        let gaps = sc.pieces.iter().filter(|p| p.gap_before > 0).count();
        let gap_bases = sc.seq.iter().filter(|&&b| b == b'N').count();
        writeln!(
            w,
            ">SCAFFOLD_{} length={} pieces={} gaps={} gap_bases={} support={}",
            i + 1,
            sc.seq.len(),
            sc.pieces.len(),
            gaps,
            gap_bases,
            sc.support
        )?;
        for chunk in sc.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

/// 写 scaffold 组成表（TSV）：scaffold / piece / contig / start / end / strand / gap_before。
/// contig 名与 contigs FASTA 的 NODE_n 对应（1-based）。
pub fn write_scaffold_placements(path: &Path, scaffolds: &[Scaffold]) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(w, "scaffold\tpiece\tcontig\tstart\tend\tstrand\tgap_before")?;
    for (i, sc) in scaffolds.iter().enumerate() {
        for (j, p) in sc.pieces.iter().enumerate() {
            writeln!(
                w,
                "SCAFFOLD_{}\t{}\tNODE_{}\t{}\t{}\t{}\t{}",
                i + 1,
                j + 1,
                p.contig + 1,
                p.start,
                p.start + p.len as i64,
                if p.flip { '-' } else { '+' },
                p.gap_before
            )?;
        }
    }
    w.flush()
}

/// 写 GFA1：S 行 + L 行（四种朝向组合的 k-1 边界重叠）。
pub fn write_gfa(path: &Path, unitigs: &[Unitig], k: usize) -> std::io::Result<()> {
    let kk = k.saturating_sub(1);
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    writeln!(w, "H\tVN:Z:1.0")?;
    for (i, u) in unitigs.iter().enumerate() {
        write!(w, "S\t{}\t", i + 1)?;
        w.write_all(&u.seq)?;
        writeln!(w, "\tKC:i:{}", u.n_kmers)?;
    }
    // 前缀索引：(前缀串的 canonical 折叠方向) → (unitig 号, 朝向)
    let fold = |b: &[u8]| -> Vec<u8> {
        let rc = revcomp_seq(b);
        if rc < b.to_vec() {
            rc
        } else {
            b.to_vec()
        }
    };
    let mut prefix_map: std::collections::HashMap<Vec<u8>, Vec<(usize, bool)>> =
        std::collections::HashMap::new();
    for (i, u) in unitigs.iter().enumerate() {
        if u.seq.len() < kk || kk == 0 {
            continue;
        }
        let p = &u.seq[..kk];
        prefix_map.entry(fold(p)).or_default().push((i + 1, true));
        let rp = revcomp_seq(p);
        // 反向朝向的前缀 = rc(正向前缀)
        prefix_map
            .entry(fold(&rp))
            .or_default()
            .push((i + 1, false));
    }
    for (i, u) in unitigs.iter().enumerate() {
        if u.seq.len() < kk || kk == 0 {
            continue;
        }
        let s = &u.seq[u.seq.len() - kk..];
        for (orient_s, suffix) in [(b'+', s.to_vec()), (b'-', revcomp_seq(s))] {
            if let Some(cands) = prefix_map.get(&fold(&suffix)) {
                for &(j, orient_p) in cands {
                    if j == i + 1 {
                        continue;
                    }
                    let orient = match (orient_s, orient_p) {
                        (b'+', true) => b'+',
                        (b'+', false) => b'-',
                        (b'-', true) => b'-',
                        _ => b'+',
                    };
                    writeln!(
                        w,
                        "L\t{}\t{}\t{}\t{}\t0M",
                        i + 1,
                        orient_s as char,
                        j,
                        orient as char
                    )?;
                }
            }
        }
    }
    w.flush()
}

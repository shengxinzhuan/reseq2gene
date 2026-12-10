#!/usr/bin/env python3
"""reseq 第二部分：用保守参考基因训练 Augustus，再预测伪基因组。

流程：
1. 从 target_gene_manifest.tsv 选 full / 高覆盖 / 高一致性的参考基因；
2. 把这些基因的 CDS 坐标平移到 target_pseudo.fa 的伪坐标；
3. autoAugTrain.pl 用这些 CDS 训练一个样本特异的 Augustus 模型；
4. 按伪染色体并行跑 augustus，合并成最终 GFF3。

所有中间文件都写在 --outdir 下，不使用 /tmp。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


# ---------------------------------------------------------------------------
# 基础解析
# ---------------------------------------------------------------------------


def parse_attrs(s: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in s.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip()
        else:
            # 兼容 GTF: gene_id "x"; transcript_id "y";
            m = re.match(r'(\S+)\s+"?([^"]+)"?', part)
            if m:
                out[m.group(1)] = m.group(2)
    return out


def open_text(path: Path):
    if str(path).endswith(".gz"):
        import gzip

        return gzip.open(path, "rt")
    return open(path, "rt")


@dataclass
class Gene:
    seqid: str
    start: int
    end: int
    strand: str


@dataclass
class Transcript:
    tid: str
    gid: str
    seqid: str
    start: int
    end: int
    strand: str


@dataclass
class Cds:
    start: int
    end: int
    phase: int
    strand: str
    seqid: str


@dataclass
class PseudoSeq:
    seqid: str
    ref: str
    pad: int
    length: int


def parse_pseudo_map(fasta: Path, default_pad: int) -> list[PseudoSeq]:
    seqs: list[PseudoSeq] = []
    with open_text(fasta) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split()
            if not parts:
                continue
            seqid = parts[0]
            meta: dict[str, str] = {}
            for tok in parts[1:]:
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    meta[k] = v
            mode = meta.get("mode", "")
            if mode and mode != "chrom":
                raise SystemExit(
                    f"目前只支持 target_pseudo.fa 的 chrom 模式，读到 mode={mode} "
                    f"（{seqid}）。region 模式的坐标不能直接由参考坐标加 pad 得到。"
                )
            ref = meta.get("ref", "")
            if not ref:
                raise SystemExit(f"伪基因组 header 缺少 ref=：{line.strip()}")
            pad = int(meta.get("pad", default_pad))
            length = int(meta.get("length", 0))
            seqs.append(PseudoSeq(seqid=seqid, ref=ref, pad=pad, length=length))
    if not seqs:
        raise SystemExit(f"没有从 {fasta} 读到带 ref= 的伪基因组记录")
    pads = {s.pad for s in seqs}
    if len(pads) != 1:
        raise SystemExit(f"伪基因组各记录的 pad 不一致：{sorted(pads)}")
    return seqs


def parse_pseudo_fasta_order(fasta: Path) -> list[tuple[str, int]]:
    order: list[tuple[str, int]] = []
    name = None
    length = 0
    with open_text(fasta) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    order.append((name, length))
                name = line[1:].split()[0]
                length = 0
            elif name is not None:
                length += len(line.strip())
    if name is not None:
        order.append((name, length))
    return order


def parse_ref_gff(
    path: Path,
) -> tuple[dict[str, Gene], dict[str, Transcript], dict[str, list[Cds]]]:
    genes: dict[str, Gene] = {}
    txs: dict[str, Transcript] = {}
    cds_by_parent: dict[str, list[Cds]] = {}
    with open_text(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            seqid, _src, typ, start, end, _score, strand, phase, attrs = cols[:9]
            try:
                s = int(start)
                e = int(end)
            except ValueError:
                continue
            a = parse_attrs(attrs)
            if typ == "gene":
                gid = a.get("ID")
                if gid and gid not in genes:
                    genes[gid] = Gene(seqid, s, e, strand)
            elif typ in ("mRNA", "transcript"):
                tid = a.get("ID")
                gid = a.get("Parent", "").split(",")[0]
                if tid and gid:
                    txs[tid] = Transcript(tid, gid, seqid, s, e, strand)
            elif typ == "CDS":
                parent = a.get("Parent", "")
                if not parent:
                    # 少数 GTF 直接给 transcript_id
                    parent = a.get("transcript_id", "") or a.get("gene_id", "")
                ph = int(phase) if phase in ("0", "1", "2") else 0
                for p in parent.split(","):
                    p = p.strip()
                    if p:
                        cds_by_parent.setdefault(p, []).append(
                            Cds(s, e, ph, strand, seqid)
                        )
    return genes, txs, cds_by_parent


def as_float(s: str, default: float = 0.0) -> float:
    try:
        return float(s)
    except (TypeError, ValueError):
        return default


def as_int(s: str, default: int = 0) -> int:
    try:
        return int(float(s))
    except (TypeError, ValueError):
        return default


def overlaps(a: tuple[int, int], b: tuple[int, int]) -> bool:
    return a[0] < b[1] and b[0] < a[1]


# ---------------------------------------------------------------------------
# 训练集选择
# ---------------------------------------------------------------------------


@dataclass
class TrainingGene:
    gid: str
    seqid: str
    pseudo_seqid: str
    pad: int
    gene: Gene
    transcript: Transcript | None
    cds: list[Cds]
    cds_bp: int
    covered: float
    identity: float
    score: float


def select_training_genes(
    manifest: Path,
    genes: dict[str, Gene],
    txs: dict[str, Transcript],
    cds_by_parent: dict[str, list[Cds]],
    pseudo: dict[str, PseudoSeq],
    min_covered: float,
    min_identity: float,
    min_len: int,
    min_placements: int,
    allow_pe_only: bool,
    max_genes: int,
) -> list[TrainingGene]:
    candidates: list[TrainingGene] = []
    txs_by_gene: dict[str, list[Transcript]] = {}
    for tx in txs.values():
        txs_by_gene.setdefault(tx.gid, []).append(tx)
    with open_text(manifest) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gid = row.get("gene_id", "")
            if not gid or row.get("status") != "full":
                continue
            cov = as_float(row.get("covered_frac", "0"))
            ident = as_float(row.get("identity", "0"))
            glen = as_int(row.get("gene_len", "0"))
            placements = as_int(row.get("placements", "0"))
            if cov < min_covered or ident < min_identity or glen < min_len:
                continue
            if placements < min_placements:
                continue
            sources = set((row.get("sources") or "").split(","))
            if not allow_pe_only and not (sources & {"dna", "protein"}):
                continue
            gene = genes.get(gid)
            if gene is None or gene.seqid not in pseudo:
                continue
            seqid = gene.seqid
            # 选择该基因的 CDS 最多的一条转录本；参考 GFF 通常只有一条。
            my_txs = [t for t in txs_by_gene.get(gid, []) if t.seqid == seqid]
            best_tx = None
            best_cds: list[Cds] = []
            best_bp = -1
            for tx in my_txs:
                cds = cds_by_parent.get(tx.tid, [])
                bp = sum(c.end - c.start + 1 for c in cds)
                if bp > best_bp:
                    best_tx, best_cds, best_bp = tx, cds, bp
            if not best_cds:
                # 回退：CDS 直接 Parent 到 gene。
                best_cds = cds_by_parent.get(gid, [])
                best_tx = None
                best_bp = sum(c.end - c.start + 1 for c in best_cds)
            if not best_cds:
                continue
            # 训练只用连续 CDS；过滤坐标不在基因体内的异常记录。
            best_cds = [
                c
                for c in best_cds
                if c.seqid == seqid and c.start >= gene.start and c.end <= gene.end
            ]
            if not best_cds:
                continue
            best_bp = sum(c.end - c.start + 1 for c in best_cds)
            score = ident * 0.6 + cov * 0.4
            candidates.append(
                TrainingGene(
                    gid=gid,
                    seqid=seqid,
                    pseudo_seqid=pseudo[seqid].seqid,
                    pad=pseudo[seqid].pad,
                    gene=gene,
                    transcript=best_tx,
                    cds=best_cds,
                    cds_bp=best_bp,
                    covered=cov,
                    identity=ident,
                    score=score,
                )
            )

    # 先按基因组顺序均匀取样，保证训练集覆盖不同染色体/支架。
    candidates.sort(key=lambda x: (x.seqid, x.gene.start, x.gid))
    if max_genes > 0 and len(candidates) > max_genes:
        n = len(candidates)
        if max_genes == 1:
            idxs = {n // 2}
        else:
            idxs = {round(i * (n - 1) / (max_genes - 1)) for i in range(max_genes)}
        pool = [candidates[i] for i in sorted(idxs)]
    else:
        pool = list(candidates)

    # 去掉重叠基因（训练时重叠 locus 容易让 etraining 学错剪接）。
    selected: list[TrainingGene] = []
    kept: dict[str, list[tuple[int, int]]] = {}
    for c in sorted(pool, key=lambda x: (-x.score, x.seqid, x.gene.start)):
        interval = (c.gene.start, c.gene.end)
        if any(overlaps(interval, x) for x in kept.setdefault(c.seqid, [])):
            continue
        kept[c.seqid].append(interval)
        selected.append(c)

    # 如果均匀取样后因重叠丢得太多，从剩余候选里按分数补足。
    if max_genes > 0 and len(selected) < max_genes:
        chosen = {c.gid for c in selected}
        for c in sorted(candidates, key=lambda x: (-x.score, x.seqid, x.gene.start)):
            if c.gid in chosen:
                continue
            interval = (c.gene.start, c.gene.end)
            if any(overlaps(interval, x) for x in kept.setdefault(c.seqid, [])):
                continue
            kept[c.seqid].append(interval)
            selected.append(c)
            chosen.add(c.gid)
            if len(selected) >= max_genes:
                break

    selected.sort(key=lambda x: (x.pseudo_seqid, x.gene.start, x.gid))
    return selected


def write_training_gff(path: Path, selected: list[TrainingGene]) -> None:
    """写 CDS-only 训练 GFF。

    autoAugTrain 的 gff2gbSmallDNA.pl 按 transcript_id/Parent 分组；这里用
    GTF 风格属性，让同一 transcript 的所有 CDS 合并成一个训练基因。
    """
    with open(path, "w") as w:
        w.write("##gff-version 3\n")
        for tg in selected:
            tid = f"{tg.gid}.t1"
            for c in sorted(tg.cds, key=lambda x: x.start):
                start = c.start + tg.pad
                end = c.end + tg.pad
                if end < start:
                    continue
                attrs = f'gene_id "{tg.gid}"; transcript_id "{tid}";'
                strand = c.strand if c.strand in ("+", "-") else tg.gene.strand
                w.write(
                    f"{tg.pseudo_seqid}\treseq_ref\tCDS\t{start}\t{end}\t.\t"
                    f"{strand}\t{c.phase}\t{attrs}\n"
                )


def write_training_tsv(path: Path, selected: list[TrainingGene]) -> None:
    with open(path, "w") as w:
        w.write(
            "gene_id\tseqid\tpseudo_seqid\tstart\tend\tstrand\t"
            "cds_count\tcds_bp\tcovered_frac\tidentity\tscore\n"
        )
        for tg in selected:
            w.write(
                f"{tg.gid}\t{tg.seqid}\t{tg.pseudo_seqid}\t"
                f"{tg.gene.start}\t{tg.gene.end}\t{tg.gene.strand}\t"
                f"{len(tg.cds)}\t{tg.cds_bp}\t{tg.covered:.4f}\t"
                f"{tg.identity:.4f}\t{tg.score:.4f}\n"
            )


# ---------------------------------------------------------------------------
# 训练 + 预测
# ---------------------------------------------------------------------------


def read_fasta_records(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = None
    buf: list[str] = []
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def filter_training_by_orf(
    outdir: Path,
    pseudo: Path,
    training_gff: Path,
    selected: list[TrainingGene],
    min_aa: int,
    require_min_genes: bool,
) -> list[TrainingGene]:
    """用 gffread 把训练 CDS 翻译成蛋白，剔除内部终止/N/移码的 locus。

    参考坐标直接平移到伪基因组后，样本里的 SNP/indel 仍可能破坏阅读框；
    这些 locus 不适合作为训练集。这里只保留完整、无内部终止的蛋白。
    """
    env = os.environ.copy()
    env["PATH"] = str(Path(env_bin("gffread")).parent) + os.pathsep + env.get("PATH", "")
    prot = outdir / "training_proteins.fa"
    log = outdir / "logs" / "gffread_training.log"
    with open(log, "wb") as lf:
        p = subprocess.run(
            [env_bin("gffread"), str(training_gff), "-g", str(pseudo), "-y", str(prot)],
            stdout=lf,
            stderr=subprocess.STDOUT,
            env=env,
        )
    if p.returncode != 0:
        raise SystemExit(f"gffread 提取训练蛋白失败，见 {log}")
    proteins = read_fasta_records(prot)
    aa = set("ACDEFGHIKLMNPQRSTVWY")
    valid: set[str] = set()
    for tid, seq in proteins.items():
        if seq.endswith("*"):
            seq = seq[:-1]
        if len(seq) >= min_aa and seq.startswith("M") and all(c in aa for c in seq):
            valid.add(tid)

    kept: list[TrainingGene] = []
    with open(training_gff) as f:
        lines = f.readlines()
    with open(training_gff, "w") as w:
        for line in lines:
            if line.startswith("#") or not line.strip():
                w.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            attrs = parse_attrs(cols[8])
            tid = attrs.get("transcript_id", "")
            if tid in valid:
                w.write(line)
    kept = [tg for tg in selected if f"{tg.gid}.t1" in valid]
    for tg in kept:
        tg.cds_bp = sum(c.end - c.start + 1 for c in tg.cds)
    if len(kept) < 100:
        msg = (
            f"ORF 过滤后只剩 {len(kept)} 个训练基因（autoAugTrain 至少需要 100）；"
            "请提高 --max-genes 或放宽 --min-identity。"
        )
        if require_min_genes:
            raise SystemExit(msg)
        print(f"[warn] {msg}（--skip-train 模式下继续）", file=sys.stderr)
    return kept




def env_bin(name: str) -> str:
    conda = os.environ.get("CONDA_PREFIX")
    if conda:
        p = Path(conda) / "bin" / name
        if p.exists():
            return str(p)
    p = shutil.which(name)
    if not p:
        raise SystemExit(f"找不到 {name}；请先 conda activate reseq-predict")
    return p


def prepare_config(outdir: Path, force: bool) -> Path:
    cfg = outdir / "augustus_config"
    # 优先用显式 AUGUSTUS_CONFIG_PATH（与 augustus 自身语义一致），
    # 否则从当前 conda 环境复制一份，训练时就不污染环境自带的 config。
    override = os.environ.get("AUGUSTUS_CONFIG_PATH")
    if override:
        src = Path(override)
    else:
        src = Path(os.environ.get("CONDA_PREFIX", "")) / "config"
    if not src.exists():
        raise SystemExit(
            "找不到 Augustus config；请在 reseq-predict 环境中运行，"
            "或设置 AUGUSTUS_CONFIG_PATH 指向 Augustus 的 config 目录。"
        )
    same = src.resolve() == cfg.resolve()
    if force and cfg.exists() and not same:
        shutil.rmtree(cfg)
    if not cfg.exists():
        shutil.copytree(src, cfg)
    return cfg


def run_logged(cmd: list[str], log: Path, cwd: Path, env: dict[str, str]) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "wb") as lf:
        lf.write(("$ " + " ".join(cmd) + "\n").encode())
        lf.flush()
        p = subprocess.run(cmd, cwd=cwd, env=env, stdout=lf, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        raise SystemExit(f"命令失败（日志 {log}）：{' '.join(cmd)}")


def train_augustus(
    outdir: Path,
    pseudo: Path,
    training_gff: Path,
    species: str,
    cfg: Path,
    force: bool,
) -> None:
    train_dir = outdir / "train"
    if force and train_dir.exists():
        shutil.rmtree(train_dir)
    train_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["AUGUSTUS_CONFIG_PATH"] = str(cfg)
    env["PATH"] = str(Path(env_bin("augustus")).parent) + os.pathsep + env.get("PATH", "")
    species_dir = cfg / "species" / species
    args = [
        env_bin("autoAugTrain.pl"),
        f"--genome={pseudo.resolve()}",
        f"--trainingset={training_gff.resolve()}",
        f"--species={species}",
        f"--workingdir={train_dir.resolve()}",
        "--optrounds=0",
        "--cpus=1",
        "--verbose",
    ]
    if species_dir.exists():
        args.append("--useexisting")
    run_logged(args, outdir / "logs" / "train.log", train_dir, env)
    if not species_dir.exists():
        raise SystemExit(f"训练结束但没有生成 species 目录：{species_dir}")


def split_pseudo(pseudo: Path, part_dir: Path) -> list[Path]:
    part_dir.mkdir(parents=True, exist_ok=True)
    parts: list[Path] = []
    name = None
    buf: list[str] = []

    def flush() -> None:
        nonlocal name, buf
        if name is None:
            return
        p = part_dir / f"{name}.fa"
        with open(p, "w") as w:
            w.write(f">{name}\n")
            seq = "".join(buf)
            for i in range(0, len(seq), 80):
                w.write(seq[i : i + 80] + "\n")
        parts.append(p)
        name = None
        buf = []

    with open_text(pseudo) as f:
        for line in f:
            if line.startswith(">"):
                flush()
                name = line[1:].split()[0]
            elif name is not None:
                buf.append(line.strip())
    flush()
    return parts


def sanitize(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s)


def predict_part(
    part: Path, out_dir: Path, species: str, cfg: Path, env: dict[str, str]
) -> Path:
    out = out_dir / f"{part.stem}.gff3"
    log = out_dir / f"{part.stem}.log"
    cmd = [
        env_bin("augustus"),
        f"--species={species}",
        "--gff3=on",
        "--uniqueGeneId=true",
        "--progress=false",
        str(part),
    ]
    with open(out, "wb") as of, open(log, "wb") as lf:
        p = subprocess.run(
            cmd, cwd=out_dir, env=env, stdout=of, stderr=lf, check=False
        )
    if p.returncode != 0:
        raise RuntimeError(f"augustus 失败：{part.name}（{log}）")
    return out


def remap_gff_attrs(attrs: str, seqid: str) -> str:
    """保证不同伪记录之间的 gene/transcript ID 不冲突。

    augustus --uniqueGeneId=true 通常已经把 seqid 放进 ID（如 PSEUDO_chr1.g1）；
    旧版本/关闭该选项时才需要补前缀。
    """
    prefix = sanitize(seqid)
    out: list[str] = []
    for part in attrs.split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
            if k in ("ID", "Parent"):
                vals = []
                for x in v.split(","):
                    if not x:
                        vals.append(x)
                    elif x == prefix or x.startswith(prefix + ".") or x.startswith(prefix + "_"):
                        vals.append(x)
                    else:
                        vals.append(prefix + "_" + x)
                v = ",".join(vals)
            out.append(f"{k}={v}")
        else:
            out.append(part)
    return ";".join(out)


def merge_predictions(
    parts: Iterable[Path],
    pseudo_order: list[tuple[str, int]],
    out_gff: Path,
) -> dict[str, int]:
    counts = {"gene": 0, "transcript": 0, "CDS": 0, "exon": 0}
    cds_bp = 0
    seen_parts = set()
    with open(out_gff, "w") as w:
        w.write("##gff-version 3\n")
        for seqid, length in pseudo_order:
            w.write(f"##sequence-region {seqid} 1 {length}\n")
        for part in parts:
            seqid = part.stem
            seen_parts.add(seqid)
            with open(part) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 9:
                        continue
                    typ = cols[2]
                    if typ in counts:
                        counts[typ] += 1
                    if typ == "CDS":
                        try:
                            cds_bp += int(cols[4]) - int(cols[3]) + 1
                        except ValueError:
                            pass
                    cols[8] = remap_gff_attrs(cols[8], seqid)
                    w.write("\t".join(cols) + "\n")
    if seen_parts != {s for s, _ in pseudo_order}:
        missing = {s for s, _ in pseudo_order} - seen_parts
        if missing:
            print(f"[warn] 这些伪记录没有预测输出：{sorted(missing)[:5]} ...", file=sys.stderr)
    counts["cds_bp"] = cds_bp
    # 兼容下游习惯：把 transcript 也报成 mRNA 计数。
    counts["mRNA"] = counts["transcript"]
    return counts


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(
        description="用保守参考基因训练 Augustus，并预测 reseq 伪基因组"
    )
    ap.add_argument("--pseudo", required=True, type=Path, help="target_pseudo.fa")
    ap.add_argument("--ref-gff", required=True, type=Path, help="参考 GFF/GTF")
    ap.add_argument("--manifest", required=True, type=Path, help="target_gene_manifest.tsv")
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--species", default="reseq_predict", help="Augustus species 名")
    ap.add_argument("--threads", type=int, default=8, help="并行 augustus 进程数")
    ap.add_argument("--max-genes", type=int, default=2000, help="最多训练基因数；0=全部")
    ap.add_argument("--min-covered", type=float, default=0.95)
    ap.add_argument("--min-identity", type=float, default=0.97)
    ap.add_argument("--min-gene-len", type=int, default=300)
    ap.add_argument("--min-placements", type=int, default=2)
    ap.add_argument(
        "--allow-pe-only",
        action="store_true",
        help="允许没有 dna/protein 锚点、仅 PE 招募的 full 基因进训练集",
    )
    ap.add_argument("--pad", type=int, default=1000, help="伪基因组默认 pad（header 缺失时）")
    ap.add_argument("--min-protein-aa", type=int, default=50, help="训练蛋白最短长度")
    ap.add_argument(
        "--no-orf-filter",
        action="store_true",
        help="不做训练 CDS 的蛋白完整性过滤（默认开启，剔除内部终止/N/移码）",
    )
    ap.add_argument("--force", action="store_true", help="重训练并覆盖已有模型/工作目录")
    ap.add_argument("--skip-train", action="store_true", help="复用已有模型，只预测")
    ap.add_argument("--skip-predict", action="store_true", help="只准备训练集/训练")
    args = ap.parse_args()

    if args.force and args.skip_train:
        raise SystemExit("--force 会重建 config/模型，不能和 --skip-train 一起用")
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    logs = outdir / "logs"
    logs.mkdir(exist_ok=True)

    pseudo_seqs = parse_pseudo_map(args.pseudo, args.pad)
    pseudo_by_ref = {x.ref: x for x in pseudo_seqs}
    pseudo_order = parse_pseudo_fasta_order(args.pseudo)
    genes, txs, cds_by_parent = parse_ref_gff(args.ref_gff)
    selected = select_training_genes(
        manifest=args.manifest,
        genes=genes,
        txs=txs,
        cds_by_parent=cds_by_parent,
        pseudo=pseudo_by_ref,
        min_covered=args.min_covered,
        min_identity=args.min_identity,
        min_len=args.min_gene_len,
        min_placements=args.min_placements,
        allow_pe_only=args.allow_pe_only,
        max_genes=args.max_genes,
    )
    if not selected:
        raise SystemExit("没有选出训练基因；放宽 --min-covered/--min-identity/--max-genes")

    training_gff = outdir / "training.gff"
    write_training_gff(training_gff, selected)
    if not args.no_orf_filter:
        before = len(selected)
        selected = filter_training_by_orf(
            outdir,
            args.pseudo.resolve(),
            training_gff,
            selected,
            args.min_protein_aa,
            require_min_genes=not args.skip_train,
        )
        print(f"[reseq-predict] ORF 过滤：{before} → {len(selected)} 个训练基因")
    write_training_tsv(outdir / "training_genes.tsv", selected)
    n_cds = sum(len(x.cds) for x in selected)
    print(
        f"[reseq-predict] 训练基因={len(selected)} CDS={n_cds} "
        f"cds_bp={sum(x.cds_bp for x in selected)}"
    )

    cfg = prepare_config(outdir, args.force)
    species_dir = cfg / "species" / args.species
    if args.skip_train and not species_dir.exists():
        raise SystemExit(f"--skip-train 但模型不存在：{species_dir}")
    if not args.skip_train:
        train_augustus(
            outdir=outdir,
            pseudo=args.pseudo.resolve(),
            training_gff=training_gff,
            species=args.species,
            cfg=cfg,
            force=args.force,
        )
        print(f"[reseq-predict] 训练完成：{cfg / 'species' / args.species}")

    summary: dict[str, object] = {
        "pseudo": str(args.pseudo),
        "ref_gff": str(args.ref_gff),
        "manifest": str(args.manifest),
        "species": args.species,
        "training_genes": len(selected),
        "training_cds": n_cds,
        "training_cds_bp": sum(x.cds_bp for x in selected),
    }
    if args.skip_predict:
        with open(outdir / "predict_summary.json", "w") as w:
            json.dump(summary, w, indent=2, ensure_ascii=False)
            w.write("\n")
        return

    env = os.environ.copy()
    env["AUGUSTUS_CONFIG_PATH"] = str(cfg)
    env["PATH"] = str(Path(env_bin("augustus")).parent) + os.pathsep + env.get("PATH", "")
    part_dir = outdir / "parts"
    parts = split_pseudo(args.pseudo, part_dir)
    print(f"[reseq-predict] 伪记录={len(parts)} 并行={args.threads}")
    pred_dir = outdir / "predictions_parts"
    pred_dir.mkdir(parents=True, exist_ok=True)
    results: list[Path] = []
    errors: list[str] = []
    with ThreadPoolExecutor(max_workers=max(1, args.threads)) as pool:
        futs = {
            pool.submit(predict_part, p, pred_dir, args.species, cfg, env): p
            for p in parts
        }
        done = 0
        for fut in as_completed(futs):
            p = futs[fut]
            done += 1
            try:
                results.append(fut.result())
            except Exception as e:  # noqa: BLE001
                errors.append(str(e))
            if done == len(futs) or done % 10 == 0:
                print(f"[reseq-predict] 预测进度 {done}/{len(futs)}", flush=True)
    if errors:
        raise SystemExit("预测失败：\n" + "\n".join(errors))

    # 按伪基因组记录顺序合并，输出确定。
    order = {s for s, _ in pseudo_order}
    results = [p for p in results if p.stem in order]
    results.sort(key=lambda p: [s for s, _ in pseudo_order].index(p.stem))
    final_gff = outdir / "predictions.gff3"
    counts = merge_predictions(results, pseudo_order, final_gff)
    summary["prediction"] = counts
    summary["gff3"] = str(final_gff)

    # 可选 GTF，方便部分下游工具。
    gtf = outdir / "predictions.gtf"
    try:
        with open(logs / "gffread.log", "wb") as lf:
            subprocess.run(
                [env_bin("gffread"), "-T", "-o", str(gtf), str(final_gff)],
                check=True,
                stdout=lf,
                stderr=subprocess.STDOUT,
                env=env,
            )
        summary["gtf"] = str(gtf)
    except Exception as e:  # noqa: BLE001
        print(f"[warn] GTF 转换失败（GFF3 仍可用）：{e}", file=sys.stderr)

    with open(outdir / "predict_summary.json", "w") as w:
        json.dump(summary, w, indent=2, ensure_ascii=False)
        w.write("\n")
    print(
        f"[reseq-predict] 完成：genes={counts['gene']} transcript={counts['transcript']} "
        f"CDS={counts['CDS']} cds_bp={counts['cds_bp']} → {final_gff}"
    )


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""评估组装结果：k-mer 召回/精度 + N50 等（纯标准库）。

用法:
  python3 eval_assembly.py --ref genome.fa --contigs out.contigs.fa \
      [--k 25] [--json report.json]

指标:
  recall    = |ref_kmers ∩ contig_kmers| / |ref_kmers|        （灵敏度，distinct canonical）
  precision = |ref_kmers ∩ contig_kmers| / |contig_kmers|     （正确率）
  weighted_precision = Σ_{contig k-mer 实例 in ref} / Σ_{contig k-mer 实例}
  N50/L50/total/max/contigs 直接由 contig 长度计算。
"""
import argparse
import gzip
import json


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    recs = []
    header, buf = None, []
    with op(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    recs.append((header, "".join(buf).upper()))
                header, buf = line[1:], []
            else:
                buf.append(line.strip())
    if header is not None:
        recs.append((header, "".join(buf).upper()))
    return recs


_COMP = str.maketrans("ACGTN", "TGCAN")
_MASK = (1 << 64) - 1


def kmers(seq, k):
    """产出 canonical k-mer（2-bit A=0,C=1,G=2,T=3；canonical=min(fwd,rc)）。
    含非 ACGT 的窗口跳过。"""
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    mask = (1 << (2 * k)) - 1
    fwd = 0
    rev = 0
    valid = 0
    rshift = 2 * k - 2
    for ch in seq:
        v = code.get(ch)
        if v is None:
            fwd = rev = 0
            valid = 0
            continue
        fwd = ((fwd << 2) | v) & mask
        rev = (rev >> 2) | ((v ^ 3) << rshift)
        if valid < k:
            valid += 1
        if valid == k:
            yield fwd if fwd < rev else rev


def n50_l50(lengths):
    lengths = sorted(lengths, reverse=True)
    total = sum(lengths)
    if total == 0:
        return 0, 0
    acc = 0
    for i, l in enumerate(lengths):
        acc += l
        if acc * 2 >= total:
            return l, i + 1
    return 0, 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--k", type=int, default=25)
    ap.add_argument("--json", default="")
    args = ap.parse_args()

    ref = read_fasta(args.ref)
    contigs = read_fasta(args.contigs)
    ref_seq = "".join(s for _, s in ref)
    ref_set = set(kmers(ref_seq, args.k))
    contig_set = set()
    contig_instances = 0
    contig_hit_instances = 0
    lengths = []
    for _, s in contigs:
        lengths.append(len(s))
        for x in kmers(s, args.k):
            contig_instances += 1
            if x in ref_set:
                contig_hit_instances += 1
            contig_set.add(x)
    inter = len(contig_set & ref_set)
    n50, l50 = n50_l50(lengths)
    report = {
        "k": args.k,
        "ref_kmers": len(ref_set),
        "contig_kmers": len(contig_set),
        "shared_kmers": inter,
        "recall": inter / len(ref_set) if ref_set else 0.0,
        "precision": inter / len(contig_set) if contig_set else 0.0,
        "weighted_precision": (
            contig_hit_instances / contig_instances if contig_instances else 0.0
        ),
        "num_contigs": len(lengths),
        "total_len": sum(lengths),
        "max_len": max(lengths) if lengths else 0,
        "n50": n50,
        "l50": l50,
    }
    print(json.dumps(report, indent=2))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(report, fh, indent=2)


if __name__ == "__main__":
    main()

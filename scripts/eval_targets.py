#!/usr/bin/env python3
"""评估 target_regions.fa / target_genes.fa 的正确性（参考坐标已知时）。

用法:
  python3 eval_targets.py --ref ref.fa --regions out.target_regions.fa \
      [--genes out.target_genes.fa] [--sample sample_genes.fa] [--json out.json]

输出:
  - 区域/基因体的长度、非 N 覆盖比例、与参考的非 N 错配数；
  - 若给 --sample（按记录顺序对应基因 1..N），额外给出与样本序列的错配，
    用于验证"同义突变样本仍被完整提取"。
"""
import argparse
import json
import sys


def read_fasta(path, full_header=False):
    seqs = []
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(buf)))
                name = line[1:] if full_header else line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs.append((name, "".join(buf)))
    return seqs


def span_of(header):
    """从 >TARGET_n region=seqid:start-end ... 提取 (seqid, start, end)。"""
    part = header.split("region=", 1)[1].split()[0]
    seqid, rng = part.rsplit(":", 1)
    a, b = rng.split("-")
    return seqid, int(a), int(b)


def compare(seq, ref):
    non_n = sum(1 for c in seq if c != "N")
    mism = sum(1 for a, b in zip(seq, ref) if a != "N" and a != b)
    return non_n, mism


def eval_file(records, refs, sample=None):
    rows = []
    tot_len = tot_non_n = tot_mism = tot_sample_mism = 0
    sample_compared = 0
    for i, (header, seq) in enumerate(records):
        seqid, start, end = span_of(header)
        if seqid not in refs:
            raise SystemExit(f"参考中找不到 seqid: {seqid} ({header})")
        refseq = refs[seqid][start:end]
        if len(refseq) != len(seq):
            raise SystemExit(
                f"长度不一致: {header} region={end - start} seq={len(seq)}"
            )
        non_n, mism = compare(seq, refseq)
        sample_mism = None
        if sample is not None and len(records) == len(sample):
            s = sample[i]
            if len(s) == len(seq):
                sample_mism = sum(
                    1 for a, b in zip(seq, s) if a != "N" and a != b
                )
        rows.append(
            {
                "header": header.split()[0],
                "start": start,
                "end": end,
                "len": len(seq),
                "non_n": non_n,
                "covered_fraction": round(non_n / len(seq), 4) if seq else 0.0,
                "mismatch_vs_ref": mism,
                "mismatch_vs_sample": sample_mism,
            }
        )
        tot_len += len(seq)
        tot_non_n += non_n
        tot_mism += mism
        if sample_mism is not None:
            tot_sample_mism += sample_mism
            sample_compared += 1
    return rows, {
        "records": len(rows),
        "total_bp": tot_len,
        "non_n_bp": tot_non_n,
        "covered_fraction": round(tot_non_n / tot_len, 4) if tot_len else 0.0,
        "mismatch_vs_ref": tot_mism,
        "mismatch_vs_sample": (
            tot_sample_mism if sample_compared > 0 else None
        ),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--genes", default="")
    ap.add_argument("--sample", default="", help="样本基因 FASTA（按记录顺序对应基因）")
    ap.add_argument("--json", default="")
    args = ap.parse_args()

    ref_recs = read_fasta(args.ref, full_header=False)
    refs = {name: seq for name, seq in ref_recs}
    total_bp = sum(len(s) for s in refs.values())
    print(f"参考: {len(refs)} 条记录 / {total_bp} bp", file=sys.stderr)
    sample = [s for _, s in read_fasta(args.sample)] if args.sample else None

    regions, rsum = eval_file(read_fasta(args.regions, full_header=True), refs, sample)
    out = {"regions": rsum, "region_rows": regions}
    if args.genes:
        genes, gsum = eval_file(read_fasta(args.genes, full_header=True), refs, sample)
        out["genes"] = gsum
        out["gene_rows"] = genes
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=2)
    json.dump(out, sys.stdout, indent=2)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()

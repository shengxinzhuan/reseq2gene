#!/usr/bin/env python3
"""评估 scaffolds：把 scaffold 片段定位回参考，检查顺序/朝向/间隙误差/误连。

用法:
  python3 eval_scaffolds.py --ref genome.fa --scaffolds out.scaffolds.fa \
      [--k 21] [--json report.json]

做法:
  1. 对参考建"全局唯一 k-mer"索引（canonical，多记录各自保留坐标）；
  2. scaffold 按 N 串切片段，每片段用唯一 k-mer 锚定 + 整段错配校验，得到
     (参考记录, start, strand)；
  3. 相邻片段若同记录同朝向且坐标单调，则为有效连接；否则记为 misjoin；
     比较 scaffold 实际 N 间隙与参考坐标推导的真间隙（仅正间隙统计误差）；
  4. 另给出 scaffold 的 N50 与 canonical k-mer 召回/精度。

注意: 参考很大（>50 Mb）时 Python 索引内存/耗时较高，本脚本面向
小—中等参考（单个染色体区域、合成基因组）的验证。
"""
import argparse
import json

from eval_assembly import kmers, n50_l50, read_fasta

_COMP_D = {"A": "T", "C": "G", "G": "C", "T": "A"}
_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def revcomp_int(x, k):
    r = 0
    for _ in range(k):
        r = (r << 2) | ((x & 3) ^ 3)
        x >>= 2
    return r


def encode_kmer(s):
    v = 0
    for ch in s:
        c = _CODE.get(ch)
        if c is None:
            return None
        v = (v << 2) | c
    return v


def build_unique_index(refs, k):
    """canon -> (rid, pos, rev)；只保留全局出现一次的 canonical k-mer。"""
    occ = []  # (canon, rev, pos) 按记录顺序，配合 rid_starts
    counts = {}
    rid_starts = []
    for seq in refs:
        rid_starts.append(len(occ))
        L = len(seq)
        for i in range(L - k + 1):
            f = encode_kmer(seq[i : i + k])
            if f is None:
                continue
            rc = revcomp_int(f, k)
            canon = f if f < rc else rc
            counts[canon] = counts.get(canon, 0) + 1
            occ.append((canon, f > rc, i))
    rid_starts.append(len(occ))
    idx = {}
    for rid in range(len(refs)):
        base = rid_starts[rid]
        for j in range(rid_starts[rid + 1] - base):
            canon, rev, pos = occ[base + j]
            if counts[canon] == 1:
                idx[canon] = (rid, pos, rev)
    return idx


def map_segment(seq, idx, refs, k, max_mm=2):
    L = len(seq)
    if L < k:
        return None
    for i in range(0, L - k + 1):
        f = encode_kmer(seq[i : i + k])
        if f is None:
            continue
        rc = revcomp_int(f, k)
        canon = f if f < rc else rc
        hit = idx.get(canon)
        if hit is None:
            continue
        rid, pos, c_rev = hit
        read_rev = f > canon
        plus = read_rev == c_rev
        start = pos - i if plus else pos - (L - k - i)
        if start < 0 or start + L > len(refs[rid]):
            continue
        mm = 0
        for j in range(L):
            rb = seq[j] if plus else _COMP_D.get(seq[L - 1 - j], "N")
            if rb != refs[rid][start + j]:
                mm += 1
                if mm > max_mm:
                    break
        if mm <= max_mm:
            return (rid, start, plus)
    return None


def split_scaffold(seq):
    """按 N 串切片段：返回 [(start, end)]；片段为纯 ACGT 区间。"""
    pieces = []
    i = 0
    n = len(seq)
    while i < n:
        while i < n and seq[i] == "N":
            i += 1
        if i >= n:
            break
        j = i
        while j < n and seq[j] != "N":
            j += 1
        pieces.append((i, j))
        i = j
    return pieces


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--scaffolds", required=True)
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--json", default="")
    args = ap.parse_args()

    refs = read_fasta(args.ref)
    ref_seqs = [s for _, s in refs]
    scaffolds = read_fasta(args.scaffolds)

    idx = build_unique_index(ref_seqs, args.k)
    ref_set = set()
    for s in ref_seqs:
        ref_set.update(kmers(s, 25))

    lengths = []
    pieces_total = 0
    pieces_mapped = 0
    joins = 0
    joins_ok = 0
    misjoins = 0
    unverifiable = 0
    overlaps = 0
    gap_errs = []
    bad_examples = []

    for hdr, seq in scaffolds:
        lengths.append(len(seq))
        pieces = split_scaffold(seq)
        placed = []
        for (a, b) in pieces:
            pieces_total += 1
            m = map_segment(seq[a:b], idx, ref_seqs, args.k)
            if m is None:
                placed.append(None)
            else:
                pieces_mapped += 1
                placed.append((m[0], m[1], b - a, m[2]))
        for i in range(1, len(placed)):
            p = placed[i - 1]
            q = placed[i]
            if p is None or q is None:
                unverifiable += 1
                continue
            joins += 1
            gap_actual = pieces[i][0] - pieces[i - 1][1]
            rid1, s1, len1, plus1 = p
            rid2, s2, len2, plus2 = q
            if rid1 != rid2 or plus1 != plus2:
                misjoins += 1
                if len(bad_examples) < 5:
                    bad_examples.append(
                        {"header": hdr, "piece": i, "reason": "ref/strand mismatch"}
                    )
                continue
            if plus1:
                expected = s2 - (s1 + len1)
                ordered = s2 > s1
            else:
                expected = s1 - (s2 + len2)
                ordered = s2 < s1
            if not ordered:
                misjoins += 1
                if len(bad_examples) < 5:
                    bad_examples.append(
                        {"header": hdr, "piece": i, "reason": "order reversal"}
                    )
                continue
            joins_ok += 1
            if expected < 0:
                overlaps += 1
            else:
                gap_errs.append(abs(gap_actual - expected))

    # k-mer recall/precision（scaffold 的 N 窗口自动跳过）
    contig_set = set()
    instances = 0
    hit_instances = 0
    for _, s in scaffolds:
        for x in kmers(s, 25):
            instances += 1
            if x in ref_set:
                hit_instances += 1
            contig_set.add(x)
    inter = len(contig_set & ref_set)
    gap_errs.sort()
    n50, _ = n50_l50(lengths)
    report = {
        "k_scaffold_eval": args.k,
        "num_scaffolds": len(lengths),
        "total_len": sum(lengths),
        "max_len": max(lengths) if lengths else 0,
        "n50": n50,
        "pieces_total": pieces_total,
        "pieces_mapped": pieces_mapped,
        "joins": joins,
        "joins_ok": joins_ok,
        "misjoins": misjoins,
        "unverifiable_joins": unverifiable,
        "overlap_joins": overlaps,
        "gap_error_median": gap_errs[len(gap_errs) // 2] if gap_errs else None,
        "gap_error_p90": gap_errs[int(len(gap_errs) * 0.9)] if gap_errs else None,
        "recall_k25": inter / len(ref_set) if ref_set else 0.0,
        "precision_k25": inter / len(contig_set) if contig_set else 0.0,
        "weighted_precision_k25": hit_instances / instances if instances else 0.0,
        "bad_examples": bad_examples,
    }
    print(json.dumps(report, indent=2))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(report, fh, indent=2)


if __name__ == "__main__":
    main()

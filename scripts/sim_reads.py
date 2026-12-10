#!/usr/bin/env python3
"""模拟 Illumina PE reads（纯标准库，无外部依赖）。

用法:
  python3 sim_reads.py --ref genome.fa --out-prefix sim --coverage 100 \
      --read-len 150 --insert 300 --insert-sd 50 --error 0.002 --seed 42 \
      [--max-bases 300000] [--mask-file gaps.tsv]

输出:
  <out-prefix>.R1.fq.gz / <out-prefix>.R2.fq.gz
  <out-prefix>.sim.json（参数记录）

模型: 均匀采样插入片段 → R1=插入片段前 read_len，R2=插入片段后 read_len 的
反向互补；替换错误按 --error 独立均匀施于每条 read；质量值统一 'I'（Q40）。
参考多记录时默认先拼接（不建模 contig 边界；请用 --max-bases 限定单区域）；
--per-record 则在每条记录内部独立采样，fragment 不跨记录。
"""
import argparse
import bisect
import gzip
import json
import math
import random


def read_fasta(path):
    """返回 [(header, seq_upper)]，支持 .gz。"""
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


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_mask(path):
    """读取遮罩区间：每行 `start<TAB>end` 或 `start-end`（0-based 半开）。"""
    out = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if "\t" in line or " " in line:
                a, b = line.replace("\t", " ").split()[:2]
            elif "-" in line:
                a, b = line.split("-", 1)
            else:
                raise SystemExit(f"无法解析遮罩行: {line!r}")
            out.append((int(a), int(b)))
    out.sort()
    return out


def overlaps_any(starts, ivals, a, b):
    """[a,b) 是否与任一遮罩区间相交（ivals 已排序）。"""
    i = bisect.bisect_right(starts, a) - 1
    if i >= 0 and ivals[i][1] > a:
        return True
    i += 1
    return i < len(ivals) and ivals[i][0] < b


def mutate(seq, err_rate, rng):
    """按 Poisson(err_rate·len) 抽错误个数，再随机位置替换（避免逐碱基判定，
    大规模模拟时快一个量级）。"""
    if err_rate <= 0:
        return seq
    lam = err_rate * len(seq)
    if lam <= 0:
        return seq
    # Knuth 采样 Poisson
    l = math.exp(-lam)
    k = 0
    p = 1.0
    while True:
        k += 1
        p *= rng.random()
        if p <= l:
            break
    e = k - 1
    if e <= 0:
        return seq
    out = list(seq)
    for _ in range(e):
        i = rng.randrange(len(out))
        out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--coverage", type=float, default=100.0)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--insert", type=int, default=300)
    ap.add_argument("--insert-sd", type=float, default=50.0)
    ap.add_argument("--error", type=float, default=0.002)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument(
        "--per-record",
        action="store_true",
        help="每条 FASTA 记录独立模拟（fragment 不跨记录边界），用于多基因/多 contig 样本",
    )
    ap.add_argument("--max-bases", type=int, default=0, help="只用参考前 N bp（0=全部）")
    ap.add_argument(
        "--mask-file",
        default="",
        help="无读数区间文件（每行 start<TAB>end 或 start-end，0-based 半开）；"
        "read 不得覆盖这些区间，但 fragment 中段可以跨过（用于测试 scaffolding）",
    )
    args = ap.parse_args()

    rng = random.Random(args.seed)
    recs = read_fasta(args.ref)
    if args.per_record:
        if args.mask_file:
            raise SystemExit("--per-record 与 --mask-file 不能同时使用")
        if args.max_bases:
            raise SystemExit("--per-record 与 --max-bases 不能同时使用")
        genomes = [s for _, s in recs if len(s) >= args.read_len * 2]
        glen = sum(len(s) for s in genomes)
        # 按长度加权选择记录
        cum = []
        acc = 0
        for s in genomes:
            acc += len(s)
            cum.append(acc)
        pick = lambda: (
            genomes[0]
            if len(genomes) == 1
            else genomes[bisect.bisect_left(cum, rng.random() * acc)]
        )
    else:
        genome = "".join(s for _, s in recs)
        if args.max_bases and len(genome) > args.max_bases:
            genome = genome[: args.max_bases]
        genomes = [genome]
        glen = len(genome)
        pick = lambda: genome
    if glen < args.read_len * 2:
        raise SystemExit(f"参考太短: {glen} bp")

    pairs = int(math.ceil(args.coverage * glen / (2 * args.read_len)))
    masks = read_mask(args.mask_file) if args.mask_file else []
    mask_starts = [a for a, _ in masks]
    skipped_mask = 0
    r1_path = args.out_prefix + ".R1.fq.gz"
    r2_path = args.out_prefix + ".R2.fq.gz"

    written = 0
    with gzip.open(r1_path, "wt", compresslevel=4) as f1, gzip.open(
        r2_path, "wt", compresslevel=4
    ) as f2:
        for i in range(pairs):
            g = pick()
            gl = len(g)
            ins_len = int(rng.gauss(args.insert, args.insert_sd))
            ins_len = max(args.read_len + 1, min(ins_len, gl))
            start = rng.randrange(0, max(1, gl - ins_len + 1))
            ins = g[start : start + ins_len]
            if len(ins) < args.read_len:
                continue
            if masks:
                a1, b1 = start, start + args.read_len
                a2, b2 = start + ins_len - args.read_len, start + ins_len
                if overlaps_any(mask_starts, masks, a1, b1) or overlaps_any(
                    mask_starts, masks, a2, b2
                ):
                    skipped_mask += 1
                    continue
            a = mutate(ins[: args.read_len], args.error, rng)
            b = mutate(revcomp(ins[-args.read_len :]), args.error, rng)
            name = f"p{i}"
            f1.write(f"@{name}/1\n{a}\n+\n{'I' * len(a)}\n")
            f2.write(f"@{name}/2\n{b}\n+\n{'I' * len(b)}\n")
            written += 1

    meta = {
        "ref": args.ref,
        "genome_len": glen,
        "pairs": written,
        "coverage": args.coverage,
        "read_len": args.read_len,
        "insert": args.insert,
        "insert_sd": args.insert_sd,
        "error": args.error,
        "seed": args.seed,
        "per_record": args.per_record,
        "mask_file": args.mask_file,
        "masked_intervals": len(masks),
        "pairs_skipped_mask": skipped_mask,
    }
    with open(args.out_prefix + ".sim.json", "w") as fh:
        json.dump(meta, fh, indent=2)
    print(json.dumps(meta))
    print(f"wrote {r1_path} / {r2_path}  ({written} pairs)")


if __name__ == "__main__":
    main()

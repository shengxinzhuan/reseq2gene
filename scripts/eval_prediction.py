#!/usr/bin/env python3
"""Evaluate a gene prediction GFF3 against the reference annotation on the
reseq pseudo-genome.

The pseudo-genome is built as ``N*[pad] + reference + N*[pad]`` (chrom mode),
so reference coordinates map to pseudo coordinates by adding ``pad`` to every
coordinate and prefixing the sequence name with ``PSEUDO_``.  Only genes that
actually sit on non-N pseudo sequence are used as the evaluation truth set;
otherwise genes in unpainted gaps would be counted as false negatives through
no fault of the predictor.

Outputs (next to ``--out-prefix``):
  <prefix>.ref_pseudo.gff3   reference annotation projected onto the pseudo genome
  <prefix>.gffcompare.*      raw gffcompare output
  <prefix>.eval.json         parsed summary
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field


# ---------------------------------------------------------------------------
# FASTA N-run index
# ---------------------------------------------------------------------------

@dataclass
class SeqInfo:
    length: int = 0
    n_runs: list[tuple[int, int]] = field(default_factory=list)


def scan_fasta(path: str) -> dict[str, SeqInfo]:
    """Return per-record length and merged N-run intervals (0-based, half-open)."""
    seqs: dict[str, SeqInfo] = {}
    name: str | None = None
    info: SeqInfo | None = None
    pos = 0
    run_start: int | None = None
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if info is not None and run_start is not None:
                    info.n_runs.append((run_start, pos))
                if name is not None:
                    seqs[name] = info
                name = line[1:].split(None, 1)[0].decode()
                info = SeqInfo()
                pos = 0
                run_start = None
                continue
            s = line.strip()
            if not s:
                continue
            assert info is not None
            # Track N runs; merge adjacent ones.
            i = 0
            n = len(s)
            while i < n:
                if s[i] in b"Nn":
                    j = i
                    while j < n and s[j] in b"Nn":
                        j += 1
                    a, b = pos + i, pos + j
                    if run_start is not None and info.n_runs and info.n_runs[-1][1] == a:
                        info.n_runs[-1] = (info.n_runs[-1][0], b)
                    elif run_start is not None:
                        run_start = a
                    else:
                        run_start = a
                    # handled below in a single pass; see merge at newline
                    i = j
                else:
                    i += 1
            # Simple approach: append runs per line then merge at record end.
            i = 0
            while i < n:
                if s[i] in b"Nn":
                    j = i
                    while j < n and s[j] in b"Nn":
                        j += 1
                    info.n_runs.append((pos + i, pos + j))
                    i = j
                else:
                    i += 1
            pos += n
    if info is not None:
        if run_start is not None:
            info.n_runs.append((run_start, pos))
        seqs[name] = info
    for si in seqs.values():
        if not si.n_runs:
            continue
        merged: list[tuple[int, int]] = []
        for a, b in si.n_runs:
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        si.n_runs = merged
    return seqs


def n_fraction(info: SeqInfo, start: int, end: int) -> float:
    """Fraction of [start, end) covered by N runs."""
    if end <= start:
        return 1.0
    total = 0
    for a, b in info.n_runs:
        if b <= start:
            continue
        if a >= end:
            break
        total += min(b, end) - max(a, start)
    return total / (end - start)


# ---------------------------------------------------------------------------
# GFF parsing / projection
# ---------------------------------------------------------------------------

def parse_attrs(s: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in s.strip().split(";"):
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
        else:
            k, v = part, ""
        out[k.strip()] = v.strip()
    return out


@dataclass
class Tx:
    tid: str
    gid: str
    seqid: str
    start: int
    end: int
    strand: str
    ftype: str
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)


def read_reference(path: str, pad: int) -> tuple[dict[str, dict], dict[str, Tx], dict[str, tuple[str, int, int, str]]]:
    """Parse a reference GFF3 and return projected genes/transcripts/features.

    Returns (genes, transcripts, cds_rows) keyed by gene/transcript id.
    Genes: gid -> {seqid,start,end,strand}
    """
    genes: dict[str, dict] = {}
    txs: dict[str, Tx] = {}
    cds_rows: dict[str, Tx] = {}
    gene_of_tx: dict[str, str] = {}

    with open(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            seqid, _src, ftype, start, end, _score, strand, phase, attrs_s = f
            start, end = int(start), int(end)
            attrs = parse_attrs(attrs_s)
            if ftype == "gene":
                gid = attrs.get("ID")
                if gid:
                    genes[gid] = {
                        "seqid": f"PSEUDO_{seqid}",
                        "start": start + pad,
                        "end": end + pad,
                        "strand": strand,
                    }
            elif ftype in ("mRNA", "transcript"):
                tid = attrs.get("ID")
                gid = attrs.get("Parent", "")
                if tid and gid:
                    gene_of_tx[tid] = gid
                    txs[tid] = Tx(
                        tid=tid,
                        gid=gid,
                        seqid=f"PSEUDO_{seqid}",
                        start=start + pad,
                        end=end + pad,
                        strand=strand,
                        ftype=ftype,
                    )
            elif ftype in ("CDS", "five_prime_UTR", "three_prime_UTR", "UTR"):
                tid = attrs.get("Parent", "")
                if not tid:
                    continue
                tx = txs.get(tid)
                if tx is None:
                    continue
                seg = (start + pad, end + pad)
                if ftype == "CDS":
                    tx.cds.append(seg)
                else:
                    tx.exons.append(seg)
    # Exons = CDS + UTR intervals merged per transcript.
    for tx in txs.values():
        segs = sorted(tx.cds + tx.exons)
        merged: list[tuple[int, int]] = []
        for a, b in segs:
            if merged and a <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        tx.exons = merged
        tx.cds.sort()
        if not tx.exons:
            tx.exons = [(tx.start, tx.end)]
    # Keep only transcripts whose gene was declared.
    txs = {k: v for k, v in txs.items() if v.gid in genes}
    return genes, txs


def write_ref_gff(
    out_path: str,
    genes: dict[str, dict],
    txs: dict[str, Tx],
    keep_genes: set[str],
    coding_only: bool = False,
) -> None:
    by_gene: dict[str, list[Tx]] = {}
    for tx in txs.values():
        if tx.gid in keep_genes:
            by_gene.setdefault(tx.gid, []).append(tx)
    with open(out_path, "w") as out:
        out.write("##gff-version 3\n")
        def _order(gid: str) -> tuple[str, int, str]:
            return (genes[gid]["seqid"], genes[gid]["start"], gid)

        for gid in sorted(keep_genes, key=_order):
            g = genes[gid]
            out.write(
                f"{g['seqid']}\tref\tgene\t{g['start']}\t{g['end']}\t.\t{g['strand']}\t.\tID={gid}\n"
            )
            for tx in sorted(by_gene.get(gid, []), key=lambda t: (t.start, t.tid)):
                out.write(
                    f"{tx.seqid}\tref\tmRNA\t{tx.start}\t{tx.end}\t.\t{tx.strand}\t.\t"
                    f"ID={tx.tid};Parent={gid}\n"
                )
                for i, (a, b) in enumerate(tx.exons if not coding_only else tx.cds, 1):
                    out.write(
                        f"{tx.seqid}\tref\texon\t{a}\t{b}\t.\t{tx.strand}\t.\t"
                        f"ID={tx.tid}.exon{i};Parent={tx.tid}\n"
                    )
                for i, (a, b) in enumerate(tx.cds, 1):
                    out.write(
                        f"{tx.seqid}\tref\tCDS\t{a}\t{b}\t.\t{tx.strand}\t0\t"
                        f"ID={tx.tid}.cds{i};Parent={tx.tid}\n"
                    )


def filter_gff_by_n(
    in_path: str,
    out_path: str,
    pseudo_index: dict[str, SeqInfo],
    max_n_frac: float,
) -> tuple[int, int]:
    """Drop gene trees whose gene span is mostly N. Keeps all 9 columns."""
    # First pass: gene spans.
    gene_span: dict[str, tuple[str, int, int]] = {}
    with open(in_path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "gene":
                continue
            attrs = parse_attrs(f[8])
            gid = attrs.get("ID")
            if gid:
                gene_span[gid] = (f[0], int(f[3]), int(f[4]))
    bad: set[str] = set()
    for gid, (seqid, start, end) in gene_span.items():
        info = pseudo_index.get(seqid)
        if info is None or n_fraction(info, start - 1, end) > max_n_frac:
            bad.add(gid)
    # Second pass: keep lines belonging to accepted gene trees.
    kept = kept_genes = 0
    with open(in_path) as fh, open(out_path, "w") as out:
        for line in fh:
            if not line:
                continue
            if line[0] == "#":
                out.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            attrs = parse_attrs(f[8])
            ids = [attrs.get(k, "") for k in ("ID", "Parent")]
            hit_bad = False
            for v in ids:
                if not v:
                    continue
                # Resolve transcript id to gene id via prefix before '.'
                gid = v.split(".")[0]
                if gid in bad or v in bad:
                    hit_bad = True
                    break
                # gene ids may themselves contain dots; check the longest prefix
                parts = v.split(".")
                for i in range(1, len(parts)):
                    cand = ".".join(parts[:i])
                    if cand in bad:
                        hit_bad = True
                        break
                if hit_bad:
                    break
            if hit_bad:
                continue
            out.write(line)
            kept += 1
    # Count genes in output.
    with open(out_path) as fh:
        for line in fh:
            if line and line[0] != "#":
                f = line.split("\t")
                if len(f) == 9 and f[2] == "gene":
                    kept_genes += 1
    return kept_genes, kept


# ---------------------------------------------------------------------------
# Gene-level recovery (independent of exact intron-chain matches)
# ---------------------------------------------------------------------------

def merge_intervals(rows: list[tuple[int, int]]) -> list[tuple[int, int]]:
    rows = sorted(rows)
    merged: list[tuple[int, int]] = []
    for a, b in rows:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged


def read_query_cds(path: str) -> dict[str, list[tuple[str, int, int, str]]]:
    """Return gene -> [(seqid, start, end, strand)] CDS intervals."""
    tx2gene: dict[str, str] = {}
    cds: dict[str, list[tuple[str, int, int, str]]] = {}
    with open(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            attrs = parse_attrs(f[8])
            if f[2] in ("mRNA", "transcript"):
                tid, gid = attrs.get("ID"), attrs.get("Parent")
                if tid and gid:
                    tx2gene[tid] = gid
            elif f[2] == "CDS":
                gid = tx2gene.get(attrs.get("Parent", ""))
                if gid:
                    cds.setdefault(gid, []).append((f[0], int(f[3]), int(f[4]), f[6]))
    return cds


def gene_recovery(
    genes: dict[str, dict],
    txs: dict[str, Tx],
    truth: set[str],
    query_cds: dict[str, list[tuple[str, int, int, str]]],
) -> dict:
    """Fraction of each truth gene's CDS covered by any query CDS (same strand)."""
    # Merge query intervals per (seqid, strand).
    q_by_key: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for rows in query_cds.values():
        for seqid, a, b, strand in rows:
            q_by_key.setdefault((seqid, strand), []).append((a, b))
    merged_q: dict[tuple[str, str], list[tuple[int, int]]] = {}
    starts: dict[tuple[str, str], list[int]] = {}
    import bisect
    for key, rows in q_by_key.items():
        m = merge_intervals(rows)
        merged_q[key] = m
        starts[key] = [a for a, _ in m]

    def cov(key: tuple[str, str], rows: list[tuple[int, int]]) -> int:
        m = merged_q.get(key)
        if not m:
            return 0
        total = 0
        ss = starts[key]
        for a, b in rows:
            j = bisect.bisect_right(ss, a) - 1
            if j < 0:
                j = 0
            k = j
            while k < len(m) and m[k][0] < b:
                total += max(0, min(b, m[k][1]) - max(a, m[k][0]))
                k += 1
        return total

    fracs: list[float] = []
    for gid in truth:
        g = genes[gid]
        key = (g["seqid"], g["strand"])
        rows: list[tuple[int, int]] = []
        for tx in txs.values():
            if tx.gid == gid:
                rows.extend(tx.cds)
        rows = merge_intervals(rows)
        denom = sum(b - a for a, b in rows)
        if denom == 0:
            continue
        fracs.append(min(1.0, cov(key, rows) / denom))

    # Reciprocal: fraction of query genes touching truth CDS at all.
    truth_by_key: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for gid in truth:
        g = genes[gid]
        rows: list[tuple[int, int]] = []
        for tx in txs.values():
            if tx.gid == gid:
                rows.extend(tx.cds)
        truth_by_key.setdefault((g["seqid"], g["strand"]), []).extend(rows)
    merged_t = {k: merge_intervals(v) for k, v in truth_by_key.items()}
    t_starts = {k: [a for a, _ in v] for k, v in merged_t.items()}
    q_hit = 0
    for rows in query_cds.values():
        hit = False
        for seqid, a, b, strand in rows:
            m = merged_t.get((seqid, strand))
            if not m:
                continue
            ss = t_starts[(seqid, strand)]
            j = max(0, bisect.bisect_right(ss, a) - 1)
            while j < len(m) and m[j][0] < b:
                if min(b, m[j][1]) > max(a, m[j][0]):
                    hit = True
                    break
                j += 1
            if hit:
                break
        if hit:
            q_hit += 1

    n = len(fracs)
    out: dict = {
        "truth_genes_scored": n,
        "query_genes_touching_truth": q_hit,
        "query_genes_total": len(query_cds),
    }
    for t in (0.1, 0.5, 0.8, 0.95):
        out[f"truth_cov_ge_{int(t * 100)}pct"] = sum(1 for x in fracs if x >= t)
        out[f"truth_cov_ge_{int(t * 100)}pct_frac"] = (
            (sum(1 for x in fracs if x >= t) / n) if n else 0.0
        )
    if fracs:
        fracs.sort()
        out["truth_cov_median"] = fracs[len(fracs) // 2]
    return out


# ---------------------------------------------------------------------------
# gffcompare
# ---------------------------------------------------------------------------

def run_gffcompare(gffcompare: str, ref: str, query: str, out_prefix: str) -> None:
    cmd = [gffcompare, "-r", ref, "-o", out_prefix, query]
    subprocess.run(cmd, check=True)


def parse_stats(stats_path: str) -> dict:
    """Parse gffcompare .stats into a flat dict."""
    metrics: dict[str, float | int | str] = {}
    with open(stats_path) as fh:
        lines = fh.readlines()
    for line in lines:
        s = line.strip()
        if s.startswith("#"):
            continue
        # Example data rows (gffcompare v0.12):
        # 'Base level:     0.0     |   100.0    |'
        parts = [p.strip() for p in s.split("|")]
        if len(parts) < 2 or ":" not in parts[0]:
            continue
        label, sn_s = parts[0].split(":", 1)
        name = label.strip()
        try:
            sn = float(sn_s)
            pr = float(parts[1])
        except ValueError:
            continue
        key = name.lower().replace(" ", "_").replace("-", "_")
        metrics[f"{key}_sn"] = sn
        metrics[f"{key}_pr"] = pr
        if sn > 0.0 and pr > 0.0:
            metrics[f"{key}_f1"] = 2 * sn * pr / (sn + pr)
        else:
            metrics[f"{key}_f1"] = 0.0
    # Header block with counts.
    text = "".join(lines)
    import re
    m = re.search(r"Query mRNAs\s*:\s*(\d+)\s+in\s+(\d+)\s+loci", text)
    if m:
        metrics["query_transcripts"] = int(m.group(1))
        metrics["query_loci"] = int(m.group(2))
    m = re.search(r"Reference mRNAs\s*:\s*(\d+)\s+in\s+(\d+)\s+loci", text)
    if m:
        metrics["ref_transcripts"] = int(m.group(1))
        metrics["ref_loci"] = int(m.group(2))
    m = re.search(r"Matching intron chains\s*:\s*(\d+)", text)
    if m:
        metrics["matching_intron_chains"] = int(m.group(1))
    return metrics


def parse_tmap_summary(tmap_path: str) -> dict:
    counts: dict[str, int] = {}
    with open(tmap_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.split("\t")
            if len(f) < 3:
                continue
            code = f[2].strip()
            counts[code] = counts.get(code, 0) + 1
    return counts


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pseudo", required=True, help="pseudo-genome FASTA")
    ap.add_argument("--ref-gff", required=True, help="reference GFF3 (reference coordinates)")
    ap.add_argument("--query", required=True, help="predicted GFF3 on the pseudo-genome")
    ap.add_argument("--out-prefix", required=True, help="output prefix (directory + stem)")
    ap.add_argument("--pad", type=int, default=1000, help="pseudo-genome padding (default 1000)")
    ap.add_argument("--max-n-frac", type=float, default=0.05,
                    help="max N fraction over a gene span to keep it as truth (default 0.05)")
    ap.add_argument("--keep-query-in-n", action="store_true",
                    help="keep predicted genes whose span is mostly N (default: drop)")
    ap.add_argument("--coding-only", action="store_true",
                    help="compare coding exons only (reference UTRs are dropped); "
                         "use this for predictors that emit CDS but no UTRs")
    ap.add_argument("--gffcompare", default=shutil.which("gffcompare") or "gffcompare")
    args = ap.parse_args()

    outdir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(outdir, exist_ok=True)

    print(f"[eval] scanning pseudo-genome N runs: {args.pseudo}", file=sys.stderr)
    pseudo_index = scan_fasta(args.pseudo)
    print(f"[eval] {len(pseudo_index)} pseudo records", file=sys.stderr)

    print(f"[eval] reading reference: {args.ref_gff}", file=sys.stderr)
    genes, txs = read_reference(args.ref_gff, args.pad)

    keep: set[str] = set()
    n_bad = 0
    missing_seq = 0
    for gid, g in genes.items():
        info = pseudo_index.get(g["seqid"])
        if info is None:
            missing_seq += 1
            continue
        if n_fraction(info, g["start"] - 1, g["end"]) <= args.max_n_frac:
            keep.add(gid)
        else:
            n_bad += 1
    print(
        f"[eval] truth genes: {len(keep)} kept, {n_bad} mostly-N, {missing_seq} seqid absent",
        file=sys.stderr,
    )

    ref_out = args.out_prefix + ".ref_pseudo.gff3"
    write_ref_gff(ref_out, genes, txs, keep, coding_only=args.coding_only)

    query_in = args.query
    query_kept = None
    if not args.keep_query_in_n:
        query_tmp = args.out_prefix + ".query_filtered.gff3"
        qgenes, qlines = filter_gff_by_n(query_in, query_tmp, pseudo_index, args.max_n_frac)
        print(f"[eval] query genes kept: {qgenes} ({qlines} feature lines)", file=sys.stderr)
        query_kept = qgenes
        query_in = query_tmp

    print(f"[eval] running gffcompare: {args.gffcompare}", file=sys.stderr)
    run_gffcompare(args.gffcompare, ref_out, query_in, args.out_prefix)

    stats_path = args.out_prefix + ".stats"
    tmap_path = args.out_prefix + ".query.gff.tmap"
    metrics = parse_stats(stats_path)
    if os.path.exists(tmap_path):
        metrics["tmap_codes"] = parse_tmap_summary(tmap_path)
    metrics["truth_genes_kept"] = len(keep)
    metrics["truth_genes_dropped_n"] = n_bad
    if query_kept is not None:
        metrics["query_genes_after_n_filter"] = query_kept
    metrics.update(gene_recovery(genes, txs, keep, read_query_cds(query_in)))
    metrics["coding_only"] = args.coding_only
    metrics["pad"] = args.pad
    metrics["max_n_frac"] = args.max_n_frac
    metrics["ref_gff"] = os.path.abspath(args.ref_gff)
    metrics["query_gff"] = os.path.abspath(args.query)

    json_path = args.out_prefix + ".eval.json"
    with open(json_path, "w") as out:
        json.dump(metrics, out, indent=2)
        out.write("\n")

    # Human-readable summary.
    def g(k: str, default: str = "NA") -> str:
        return f"{metrics[k]:.2f}" if isinstance(metrics.get(k), float) else str(metrics.get(k, default))

    print("\n=== prediction vs reference ===")
    for level in ("base_level", "exon_level", "intron_level", "intron_chain_level",
                  "transcript_level", "locus_level"):
        if f"{level}_sn" in metrics:
            label = level.replace("_level", "").replace("_", " ")
            print(
                f"{label:14s}  Sn {g(level + '_sn'):>6s}  Pr {g(level + '_pr'):>6s}"
                + (f"  F1 {g(level + '_f1'):>6s}" if f"{level}_f1" in metrics else "")
            )
    print(
        f"loci       query {metrics.get('query_loci', 'NA')} / ref {metrics.get('ref_loci', 'NA')}"
    )
    if "truth_genes_scored" in metrics:
        print(
            "gene CDS   covered >=50%: "
            f"{metrics.get('truth_cov_ge_50pct_frac', 0) * 100:.1f}%  "
            f">=80%: {metrics.get('truth_cov_ge_80pct_frac', 0) * 100:.1f}%  "
            f">=95%: {metrics.get('truth_cov_ge_95pct_frac', 0) * 100:.1f}%  "
            f"median: {metrics.get('truth_cov_median', 0) * 100:.1f}%"
        )
    print(f"[eval] wrote {json_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

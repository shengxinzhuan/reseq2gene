#!/usr/bin/env bash
# bench_reseq.sh — memory/time regression harness for `reseq2gene assembly`.
#
# Default: self-contained micro benchmark (synthetic 200 kb reference +
# simulated 20x PE150 reads), reports wall clock and peak RSS (VmHWM +
# /usr/bin/time) and contig N50. Use --full to benchmark the real
# (anonymized) reference dataset (paths via env vars, run on a compute node).
#
# Usage:
#   scripts/bench_reseq.sh [--ref FASTA] [--cpu N] [--k K] [--tag NAME]
#                          [--outdir DIR] [-- <extra reseq2gene args...>]
#   REF=... GFF=... R1=... R2=... scripts/bench_reseq.sh --full
#
# Results are appended as one TSV line per run to $OUTDIR/bench.tsv and
# echoed to stdout, so A/B runs can be diffed mechanically. Set MD5CHECK=1
# to additionally record a digest over the key outputs (byte-identity A/B).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${RESEQ_BIN:-$ROOT/target/release/reseq2gene}"
[[ -x "$BIN" ]] || { echo "no binary at $BIN (RESEQ_BIN to override)"; exit 1; }

CPU=8; K=25; TAG="run"; OUTDIR=""; EXTRA=(); SYNTH=1; REF=""; MODE=""
while [[ $# -gt 0 ]]; do case "$1" in
  --ref)   REF="$2"; SYNTH=0; shift 2;;
  --cpu)   CPU="$2"; shift 2;;
  --k)     K="$2"; shift 2;;
  --tag)   TAG="$2"; shift 2;;
  --outdir) OUTDIR="$2"; shift 2;;
  --full)  MODE=full; SYNTH=0; shift;;
  --)      shift; EXTRA=("$@"); break;;
  *) echo "unknown arg: $1"; exit 1;;
esac; done

[[ -n "$OUTDIR" ]] || OUTDIR="$ROOT/work/bench_$TAG"
mkdir -p "$OUTDIR"
TSV="$OUTDIR/bench.tsv"

if [[ "$MODE" == full ]]; then
  : "${REF:?REF required}"; : "${R1:?R1 required}"
  ARGS=(assembly "$R1" ${R2:+"$R2"} --ref "$REF" ${GFF:+--gff "$GFF"}
        --k "$K" --cpu "$CPU")
elif [[ "$SYNTH" == 1 ]]; then
  # deterministic synthetic reference (LCG, single sequence) + reads
  REF="$OUTDIR/ref.fa"
  python3 - "$REF" <<'PY'
import sys
p = sys.argv[1]
s, x = [], 12345
for i in range(200_000):
    x = (1103515245 * x + 12345) & 0x7FFFFFFF
    s.append("ACGT"[x % 4])
with open(p, "w") as f:
    f.write(">synth\n")
    for i in range(0, len(s), 80):
        f.write("".join(s[i:i+80]) + "\n")
PY
  # minimal deterministic annotation: 18 genes, single CDS, mixed strands
  GFF="$OUTDIR/ref.gff3"
  python3 - "$GFF" <<'PY'
import sys
with open(sys.argv[1], "w") as f:
    f.write("##gff-version 3\n")
    for i in range(18):
        st = 8000 + i * 10000
        ln = 900 * (i % 3 + 1)
        en = st + ln
        strand = "+" if i % 2 else "-"
        f.write(f"synth\tbench\tgene\t{st}\t{en}\t.\t{strand}\t.\tID=g{i};Name=g{i}\n")
        f.write(f"synth\tbench\tCDS\t{st}\t{en}\t.\t{strand}\t0\tID=cds{i};Parent=g{i}\n")
PY
  python3 "$ROOT/scripts/sim_reads.py" --ref "$REF" --out-prefix "$OUTDIR/r" \
      --coverage 20 --read-len 150 --insert 300 --insert-sd 40 --error 0.02 --seed 42
  ARGS=(assembly "$OUTDIR/r.R1.fq.gz" "$OUTDIR/r.R2.fq.gz" --ref "$REF" --gff "$GFF"
        --k "$K" --cpu "$CPU")
else
  : "${R1:?R1 required}"; : "${GFF:?GFF required with --ref}"
  ARGS=(assembly "$R1" ${R2:+"$R2"} --ref "$REF" --gff "$GFF" --k "$K" --cpu "$CPU")
fi
ARGS+=("${EXTRA[@]}")

TIMEF="$OUTDIR/run.time"
/usr/bin/time -v "$BIN" "${ARGS[@]}" -o "$OUTDIR/out" >"$OUTDIR/run.log" 2>"$TIMEF"
WALL=$(grep -oP 'Elapsed \(wall clock\) time .*?: \K\S+' "$TIMEF")
RSS=$(awk '/Maximum resident set size/{print $6}' "$TIMEF")
RSS_GB=$(python3 -c "print(f'{$RSS/1048576:.2f}')")
# reseq2gene logs to stderr; mem_report() prints "(HWM X.XX GB, RSS ...)"
HWM=$(grep -oP 'HWM \K[0-9.]+(?= GB)' "$TIMEF" | sort -g | tail -1)
N50=$(python3 - "$OUTDIR/out.assembly_stats.json" <<'PY'
import json,sys
d=json.load(open(sys.argv[1]))
c=d.get('contigs',d); print(c.get('n50',0))
PY
)
MD5="-"
if [[ "${MD5CHECK:-0}" == 1 ]]; then
  MD5=$( (cd "$OUTDIR" && md5sum out.contigs.fa out.scaffolds.fa out.target_pseudo.fa \
         out.target_pseudo.gff3 out.target_gene_manifest.tsv 2>/dev/null | md5sum | cut -c1-8) )
fi
echo -e "$TAG\tk=$K\tcpu=$CPU\twall=$WALL\tmaxrss=${RSS_GB}GB\tvmhwm=${HWM:-?}GB\tn50=$N50	md5=$MD5" | tee -a "$TSV"

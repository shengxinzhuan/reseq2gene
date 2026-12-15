# Spliced acceptance engine: on by default (--no-spliced to opt out)

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/spliced.md](../spliced.md)


![reseq2gene spliced acceptance](../spliced.svg)

Why this exists: in the Ref-A genus batch (31 samples, ~10–25% within-genus
point divergence) genes_full swings between 4% and 56% across samples, and
missing loci are 100% zero-placement; "coverage ≥ 0.9 yet identity < 0.9"
appears at most 16 times batch-wide — the loss lives at the **anchoring
layer**, not the threshold layer: exact DNA k-mers (k = 21/25) and ≥8aa
contiguous protein seeds shatter under point divergence, and multi-exon genes
cannot chain in a model of "one start per contig + gapless projection
`pl.start+i`". The channel drives **miniprot** as a subprocess by default (same idiom as
`predict` calling Python or dupscan calling jcvi): for **zero-placement**
contigs (≥ 300 bp, unplaced by DNA/protein/PE) it takes the gene-protein
library (concatenated multi-CDS translations from the GFF) through
`miniprot -t CPU -G <max_intron>`, cuts **gap-free exon blocks** along the
`cs:Z` tape wherever the alignment fully balances, and feeds them with
`qstart` into the same column vote. Intron columns honestly stay `N` (not
counted as covered), in-block indels force a split so downstream columns do
not drift with the reference projection, and true deletions stay zero-placed —
the no-overclaim semantics match the default channels exactly.

```bash
reseq2gene assembly r1.fq.gz r2.fq.gz \
    --ref ref.fa --gff ref.gff3 --dup-groups ref.dup_groups.tsv \
    --k 25 --flank 5000 --cpu 32 -o out/reseq        # no flag needed: on by default
reseq2gene assembly … --no-spliced -o out/reseq      # escape hatch: pre-default path
```

| Flag | Default | Meaning |
|---|---|---|
| `--no-spliced` | off (i.e. the channel runs) | opt out of spliced acceptance; artifacts become byte-identical to the pre-default path |
| `--spliced` | — (kept for compatibility) | the channel is already on; passing it is a pure no-op for scripts |
| `--miniprot-bin` | `miniprot` | engine path (bare name resolved via PATH) |
| `--spliced-min-contig` | 300 | shortest contig handed to the engine (bp) |
| `--spliced-min-block` | 24 | shortest accepted placement block (codons) |
| `--spliced-max-intron` | 200000 | max intron (passed through as miniprot `-G`) |

Observability: stderr banner `spliced: ...` with block / contig / query counts;
JSON keys `spliced_placements`, `spliced_contigs`, `spliced_queries`,
`spliced_no_cs` are injected only when enabled; the artifact
`<out>[.canvas].spliced.paf` lives and dies with those keys; manifest `sources`
gains a dedicated `spliced` token.

Boundaries and known behavior: now that the channel is default-on, the engine
preflight runs **first** — a missing miniprot aborts `assembly` immediately
with a `--miniprot-bin` hint, before even the input-file checks (never a
silent downgrade); `--no-spliced` output never touches the engine; combining
`--spliced` with `--no-spliced`, or passing companion flags under
`--no-spliced`, errors out as contradictory intent; annotation-free pure
de-novo runs skip the channel silently.

**Unified default across the three modes** (one placement-layer channel, no
per-mode fork): pan multi-reference runs it once per canvas against that
canvas's own protein library; under `--phase` each canvas re-extraction reruns
miniprot and overwrites that canvas's `.spliced.paf` (per-canvas results stay
independent; the e2e fixture confirms lineage assignments are unchanged by
spliced placements); under `--ploidy` the dosage four-laws layer ignores
spliced placements (`dup_dosage` skips Spliced rows to keep one dosage unit;
the purge gate only clears Dna rows) — spliced only affects the presence /
column-vote layer. A profile-HMM (BUSCO-style) channel was evaluated and
deferred — criteria and restart conditions in
[docs/references.md](../references.md), last section. Real-batch cost is
measured in the [genus A/B benchmark](bench.md).

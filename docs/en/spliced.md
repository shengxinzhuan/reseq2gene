# Spliced acceptance engine: on by default (`--no-spliced` turns it off)

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/spliced.md](../spliced.md)

![reseq2gene spliced acceptance](../spliced.svg)

Why this channel is needed: in the Ref-A within-genus batch (31 samples, ~10–25%
within-genus point divergence), genes_full varies between 4% and 56% across
samples, and missing loci are 100% zero-placed; "coverage ≥ 0.9 but identity
< 0.9" occurs at most 16 times batch-wide — the loss is at the **anchoring
layer**, not the threshold layer: DNA unique k-mers (k=21/25) and ≥8aa
contiguous protein seeds shatter under point divergence, and multi-exon genes
cannot chain in the column-vote model of "one start per contig + gapless
projection `pl.start+i`". The channel calls **miniprot** as a subprocess by
default (the same pattern as `predict` calling python or dupscan calling
jcvi): for **zero-placement** contigs (≥300 bp, placed by neither DNA,
protein nor PE channel) against the gene-protein library (multi-CDS
concatenated translations from the GFF), it runs
`miniprot -t CPU -G <max_intron>` for protein-to-genome spliced alignment,
cuts **gap-free exon blocks** along the `cs:Z` tape wherever the alignment
fully balances, and feeds them with `qstart` into the same column vote.
Intron columns honestly stay N (not counted as covered); in-block indels force
a split so downstream column coordinates do not drift with the reference
projection; true deletions remain zero-placed and honestly missing — the
no-overclaim semantics match the default channels exactly.

```bash
reseq2gene assembly r1.fq.gz r2.fq.gz \
    --ref ref.fa --gff ref.gff3 --dup-groups ref.dup_groups.tsv \
    --k 25 --flank 5000 --cpu 32 -o out/reseq        # no flag needed: on by default
reseq2gene assembly … --no-spliced -o out/reseq      # turn off: back to the old default path
```

| Flag | Default | Meaning |
|---|---|---|
| `--no-spliced` | off (i.e. the channel runs) | turn spliced acceptance off; all artifacts are byte-identical to the pre-default path when off |
| `--spliced` | — (kept for compatibility) | the channel is already on; a pure no-op for legacy scripts |
| `--miniprot-bin` | `miniprot` | engine path (bare name resolved via PATH; a directory path resolved as a file) |
| `--spliced-min-contig` | 300 | shortest contig handed to the engine (bp) |
| `--spliced-min-block` | 24 | shortest placement block entering the column vote (codons) |
| `--spliced-max-intron` | 200000 | max intron (passed through as miniprot `-G`) |

Artifacts and observability: stderr banner `spliced: miniprot blocks=N
placed contigs=N query library=N`; JSON keys `spliced_placements` /
`spliced_contigs` / `spliced_queries` / `spliced_no_cs` are written only when
enabled; the artifact `<out>[.canvas].spliced.paf` lives and dies with those
keys; the manifest `sources` column gains a dedicated `spliced` token
(alongside other sources).

Boundaries and known behavior: with the channel default-on, the engine
preflight runs **earlier** — a missing miniprot aborts `assembly` right at the
start (rc≠0) with a `--miniprot-bin` hint (before input-file checks), never a
silent downgrade; `--no-spliced` artifacts never touch the engine; combining
`--spliced` with `--no-spliced`, or passing companion flags under
`--no-spliced`, errors out as contradictory intent; annotation-free pure
de-novo runs skip the channel silently (zero impact, same as the fill-gaps
skip notice).

**Unified default across the three modes** (one placement-layer channel, no
per-mode fork): pan multi-reference = run once per canvas, each against its
own canvas's protein library; `--phase` = each canvas re-extraction reruns
miniprot and overwrites that canvas's `.spliced.paf` (per-canvas results stay
independent; lineage assignments are unchanged by spliced placements — the
end-to-end test confirms all loci keep their lineage); `--ploidy` = the dosage
rule layer ignores spliced placements (`dup_dosage` skips Spliced sources to
avoid mixed dosage units; the purge gate only clears Dna rows, so spliced
rows are naturally immune), affecting only the presence / column-vote layer.
A profile-HMM (BUSCO-style) channel was evaluated and deferred — criteria and
restart conditions are in the last section of [references.md](../references.md).
Real-batch cost is measured in [bench.md](bench.md), "Within-genus acceptance
A/B".

# Benchmarks & performance

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/bench.md](../bench.md)

## Benchmarks

A plant genome + related-species resequencing data (PE 150 bp, ~19×; the reference is collaborator data, referred
to throughout by the anonymized codename Ref-A):

- reference 386 Mb, 27,381 genes; pseudo-genome 356 MB, 482 records;
- 2,000 candidate conservative genes → 1,805 after ORF filtering
  (8,219 CDS, 2.24 Mb);
- training-set self-evaluation accuracy ≈ 0.606;
- whole pseudo-genome prediction (Augustus) produced `predictions.gff3` /
  `.gtf`.

External control on the same pseudo-genome (ANNEVO, 13 minutes, 20,824 genes
/ 25.96 Mb CDS), compared against the reference annotation per CDS (only the
19,552 reference genes in non-N regions):

| Level | Sn | Pr | F1 |
|---|---:|---:|---:|
| Base | 86.40 | 81.30 | 83.77 |
| Exon | 74.40 | 71.90 | 73.13 |
| Locus | 46.40 | 45.10 | 45.74 |

Gene-level CDS coverage: ≥50% for 78.6%, ≥95% for 66.7%, median 100%. BUSCO
(embryophyta_odb10, protein mode): C 86.2% [S 84.6%, D 1.6%] vs C 82.2% for
the reference annotation itself.

### Full evaluation of dup grouping: ANNEVO + BUSCO across all three runs

The point of pile-back is "restore genes that should be there" without
manufacturing false duplicates — and that claim deserves an independent
predictor's verdict. The same Ref-A data yielded three pseudo-genomes (no
grouping / internal / jcvi, all full-feature), and all three went through one
identical downstream chain: ANNEVO (Magnoliopsida model) gene prediction →
gffread protein extraction → BUSCO 6.1 (proteins mode, embryophyta_odb10,
n = 1,614):

| pseudo-genome | placed coverage | predicted proteins | Complete [S / D] | Fragmented | Missing |
|---|---|---|---|---|---|
| baseline (no grouping) | 206.0 Mb | 20,538 | 86.1% [84.4 / 1.6] | 4.1% | 9.9% (159) |
| `--dup-groups` internal | 208.6 Mb | 20,579 | 86.0% [84.3 / 1.7] | 4.3% | 9.7% (157) |
| `--dup-groups` jcvi | 225.2 Mb | 20,948 | 86.1% [84.5 / 1.6] | 4.3% | 9.6% (155) |

- **no side effects**: completeness C stays flat (the ±0.1 pp spread is a
  handful of BUSCOs sitting on the hmmsearch threshold line, varying run to
  run — which is also exactly the gap between the 86.2% anchor above and the
  86.1% baseline row, not a regression), and the duplication rate D does not
  move (1.6% ↔ 1.7%) — pile-back copies *the same gene* back by design, so
  BUSCO's single-copy expectation is not broken;
- **right direction**: Missing falls monotonically (159 → 157 → 155), in
  step with gene-level `missing` 28 → 15 / 69 → 27, total placed coverage
  +2.51 / +19.2 Mb, and predicted proteins +41 / +410 — gene bodies that
  actually land on the canvas are what let the predictor emit full-length
  models.

All three pseudo-genomes individually passed md5-freeze guards, so nothing
drifted on the input side.

### Pangenome A/B: four canvases vs single reference (Ref-B, ANNEVO + BUSCO)

The completeness side of the Ref-B four-genome chain runs the same downstream
as the section above (ANNEVO Magnoliopsida → gffread proteins → BUSCO 6.1,
embryophyta_odb10, n = 1,614); the control is the same within-lineage sample
run single-reference on its own lineage canvas with all features on:

| Pseudo-genome | Wall clock | Peak RSS | full / missing genes | Placed coverage | Proteins | Complete [S / D] | F | M |
|---|---:|---:|---|---:|---:|---|---:|---:|
| Single-reference baseline | 13 m 02 s | 33.8 GB | 22,092 / 197 | 103.6 Mb | 19,631 | 98.0% [97.1 / 0.9] | 1.3% | 0.7% (11) |
| Pan, four canvases (within-lineage canvas slice) | 1 h 48 m | 33.8 GB | 22,344 / 29 | 104.5 Mb | 19,663 | 98.1% [97.1 / 1.0] | 1.4% | 0.6% (9) |

- **borrowing is real gain**: manifest missing 197 → 29 (−85%), with 142 genes
  / 401.6 kb piled back as `dup_share=xspecies` on the within-lineage canvas slice; an
  independent predictor confirms the direction — BUSCO Missing 11 → 9, C
  +0.1 pp, S flat; D 15 → 16 is ±1-BUSCO threshold-line noise (same phenomenon
  as the Ref-A three-run evaluation), not a duplication-rate rise;
- **uneven cost, zero memory increment (attribution corrected)**: the ×8 wall
  clock nominally comes from Phase B running once per canvas (Phase A still
  runs once globally), but rotated-order per-stage timings show the bulk is
  one canvas's **data-specific purge blowup** (~98% of wall, independent of
  declaration position — see the corrected bullet in the canvas-pruning
  section of [pan.md](pan.md)) — linear extrapolation from canvas count overestimates what
  pruning or parallelism can buy; with `--allele-pair-budget` the same batch
  reruns in 41 m 22 s; peak RSS is identical to the single reference
  (33.8 GB, dominated by the read cache, independent of canvas count).

### Genus-level acceptance A/B: spliced acceptance (Ref-A genus batch, hardest sample)

One sample, one protocol (same flags as the original batch: dup-groups, k 25,
flank 5000, cpu 32), run twice. This is the batch's most missing-hit sample:
genes_full 3745/27381 with all 3040 missing loci zero-placed (re-run with the
current binary, the manifest matches the original batch column for column):

| Run | Wall | Peak RSS | full / partial / missing (all zero-placed) | spliced placements |
|---|---:|---:|---|---|
| `--no-spliced` (= the old default) | 12 m 56 s | 48.15 GB | 3745 / 20596 / 3040 | — |
| spliced acceptance (**now the default**) | 12 m 39 s | 48.15 GB | 3658 / 20722 / 3001 | 2638 blocks · 534 contigs (26232 protein queries, 0 records without cs) |

- **Rescued**: missing 3040 → 3001 (−39; flips: missing→full 2,
  missing→partial 37, partial→full 9); 1380 manifest rows gained a `spliced`
  source;
- **Cost inside the noise**: wall 12 m 56 s → 12 m 39 s, peak RSS +4 MB — the
  miniprot pass (26232 queries × 534 target contigs) did not move the needle;
- **Why the rescue is only −1.3% (measured boundary)**: the residual missing
  set here lives at the **contig layer** — 3001 loci have no placeable contig
  at all (unrecruited reads / assembly gaps / true deletions). The channel is
  an *acceptor*, not a *retainer*: it harvests assembled-but-unplaced contigs,
  and no protein-level engine can fabricate evidence at a locus with no
  contig. This is the concrete shape of the profile-HMM restart criterion in
  docs/references.md;
- **full −87 is an honest demotion, not a regression**: all 98 full→partial
  rows simultaneously gained a `spliced` source and lost covered_bp (mean
  −141 bp; one spot-checked locus — ID anonymized — went covered
  1776→1496 while identity rose 0.9758→0.9799; 17/98 already sat in dup
  groups). Once a second copy enters,
  the column vote flips disagreeing columns to `N` and the full gate
  (covered_frac ≥ 0.9) breaks. That turns a false "single consensus over the
  whole locus" into a truthful two-copy ambiguity;
- **Fixture and real batch pin different ends**: multi-exon chaining across a
  3700 bp intron-length difference is the capability verified 32/32 by the
  synthetic fixture; this hardest sample's loss spectrum is dominated by
  contig-layer gaps. Both facts are on the record; neither borrows the other's
  credibility.

**Dual-track guard at default-ization** (same dataset and flags as the
Performance section): the `--no-spliced` track matched all 12 frozen
artifacts — **ALL12** (wall 15 m 29 s / 43.34 GB; the old default path is
byte-for-byte intact); two independent default-track runs matched all 13
artifacts (12 + `spliced.paf`) **byte-identically to each other**, and the
baseline `bench/baseline_refA_spliced.md5` is now committed (first run wall
14 m 50 s / 43.52 GB — inside guard-track noise). On that sample (the
high-recall end of the genus batch) spliced ON moved full 20188→20202,
partial 5089→5110, missing 2104→2069 (−35; banner 3944 blocks · 731 contigs)
— same direction as the hardest sample, magnitude sample-dependent. The
compat arm `--spliced` on the new binary matched the previous ON-track
artifacts **5/5 byte-for-byte** (pure no-op, proven on real data).

## Performance (assembly, measured)

Same dataset (PE 150, 31.34 M read pairs; reference 386 Mb / 27,381 genes),
`--cpu 64 --k 25`, with all optional features enabled (`--max-recall
--fill-gaps --local-assemble --alt-pseudo`):

| Mode | Total wall clock | Peak memory (VmHWM) | Output equivalence |
|---|---|---|---|
| Baseline (v0.1, pre-read-cache) | 19 min 43 s | **55.3 GB** (during unitigs; 32.0 GB after counting) | — |
| Default (`--read-cache ram`) | **15 min 57 s** | **43.5 GB** | all 12 frozen md5s identical ✓ |
| Low-residency (`--read-cache disk`) | **14 min 37 s** | **34.2 GB** | all 12 frozen md5s identical ✓ |
| Low-memory approximate (`--count-backend sketch --read-cache disk --max-mem 16G`) | 15 min 18 s | **20.4 GB** | approximate (~fp false solids, rare ±1 counts), no byte check |

The counting path (exact table → Bloom-gated solid-only) and the read-cache
form (resident → disk-streamed) are orthogonal switches; the default path
stays **byte-reproducible**, and disk caching is actually faster (it removes
the 11 GB buffer's allocation and first-touch cost). With the S3
parallelization the default path re-measured 15 min 17 s / 43.4 GB; stages
(s): count 247 → unitig 232 → cleanup 34 → scaffold 90 → target 73 → gapfill
84 → local-asm 131 (count varies ±20% with shared-disk IO).

For reference: Easy353's authors report <30 min / <10 GB per sample, but it
processes only the 353 loci and defines the task differently, so that figure
is not a direct comparison; the table above is the full pipeline over all
27,381 annotated genes + pseudo-genome + allele purging + secondary gap
filling.

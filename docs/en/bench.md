# Benchmarks & performance

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/bench.md](../bench.md)

## Benchmarks

A plant genome + related-species resequencing data (PE 150 bp, ~19×; the
reference is collaborator data, referred to throughout by the anonymized
codename Ref-A):

- reference genome 386 Mb, 27,381 genes; pseudo-genome 356 MB, 482 records;
- 2,000 candidate conservative genes → 1,805 after ORF filtering (8,219 CDS,
  2.24 Mb);
- training-set self-evaluation accuracy ≈ 0.606;
- whole pseudo-genome Augustus prediction produced `predictions.gff3` / `.gtf`.

External control on the same pseudo-genome (ANNEVO, 13 minutes, 20,824 genes /
25.96 Mb CDS), compared against the reference annotation per CDS (only the
19,552 reference genes inside non-N regions):

| Level | Sn | Pr | F1 |
|---|---:|---:|---:|
| Base | 86.40 | 81.30 | 83.77 |
| Exon | 74.40 | 71.90 | 73.13 |
| Locus | 46.40 | 45.10 | 45.74 |

Gene-level CDS coverage: ≥50% for 78.6%, ≥95% for 66.7%, median 100%. BUSCO
(embryophyta_odb10, protein mode): C 86.2% [S 84.6%, D 1.6%] vs C 82.2% for
the reference annotation itself.

### Full evaluation of dup grouping: ANNEVO + BUSCO across all three runs

Pile-back aims to restore genes that should be there, not to manufacture false
duplicates; this claim needs to be tested by an independent predictor. Three
pseudo-genomes from the same Ref-A data (no grouping / internal / jcvi, all
full-feature) went through one identical downstream chain: ANNEVO
(Magnoliopsida model) gene prediction → gffread protein extraction → BUSCO 6.1
(proteins mode, embryophyta_odb10, n = 1,614):

| pseudo-genome | placed coverage | predicted proteins | Complete [S / D] | Fragmented | Missing |
|---|---|---|---|---|---|
| baseline (`--no-dup-groups`) | 206.0 Mb | 20,538 | 86.1% [84.4 / 1.6] | 4.1% | 9.9% (159) |
| `--dup-groups` internal | 208.6 Mb | 20,579 | 86.0% [84.3 / 1.7] | 4.3% | 9.7% (157) |
| `--dup-groups` jcvi | 225.2 Mb | 20,948 | 86.1% [84.5 / 1.6] | 4.3% | 9.6% (155) |

- **No side effects**: completeness C stays flat (the ±0.1 pp spread comes
  from a handful of BUSCOs sitting on the hmmsearch threshold line and varying
  between runs — exactly the gap between the 86.2% anchor above and the 86.1%
  baseline row; not a regression), and the duplication rate D does not move
  (1.6% ↔ 1.7%) — pile-back copies back *the same gene* by design, so BUSCO's
  single-copy expectation is not broken;
- **Right direction**: Missing falls monotonically (159 → 157 → 155), in step
  with gene-level `missing` 28 → 15 / 69 → 27, total placed coverage
  +2.51 / +19.2 Mb, and predicted proteins +41 / +410 — once gene bodies
  actually land on the canvas, the predictor emits more full-length models.

All three pseudo-genomes individually passed md5 freeze checks; nothing
drifted on the input side.

### Pangenome A/B: four canvases vs single reference (Ref-B, ANNEVO + BUSCO)

The completeness side of the Ref-B four-genome chain uses the same downstream
as the section above (ANNEVO Magnoliopsida prediction → gffread proteins →
BUSCO 6.1 proteins, embryophyta_odb10, n = 1,614); the control is the same
within-lineage sample run single-reference on its own lineage canvas with all
features on:

| Pseudo-genome | Wall clock | Peak memory | full / missing genes | Placed coverage | Proteins | Complete [S / D] | F | M |
|---|---:|---:|---|---:|---:|---|---:|---:|
| Single-reference baseline | 13 m 02 s | 33.8 GB | 22,092 / 197 | 103.6 Mb | 19,631 | 98.0% [97.1 / 0.9] | 1.3% | 0.7% (11) |
| Pan, four canvases (within-lineage canvas slice) | 1 h 48 m | 33.8 GB | 22,344 / 29 | 104.5 Mb | 19,663 | 98.1% [97.1 / 1.0] | 1.4% | 0.6% (9) |

- **Borrowing is real gain**: manifest missing 197 → 29 (−85%), with 142
  genes / 401.6 kb piled back as `dup_share=xspecies` on the within-lineage
  canvas slice; the direction is confirmed on an independent predictor — BUSCO
  Missing 11 → 9, C +0.1 pp, S flat; D 15 → 16 is ±1-BUSCO hmmsearch
  threshold-line noise (the same phenomenon as in the Ref-A three-run
  evaluation), not a duplication-rate rise;
- **Uneven cost, zero memory increment (attribution corrected)**: the 8× wall
  clock nominally comes from Phase B running once per canvas (Phase A still
  runs once globally), but rotated declaration order + per-stage timing show
  the bulk is **one canvas's data-specific purge blowup** (~98%, independent
  of declaration position; see the attribution-corrected bullet in the
  "Canvas pruning" section of [pan.md](pan.md)) — linear extrapolation from
  canvas count overestimates what pruning or parallelism can buy; with the
  `--allele-pair-budget` fuse the same command reruns in 41 m 22 s; peak
  memory is identical to the single reference (33.8 GB, dominated by the read
  cache, independent of canvas count).

### Within-genus acceptance A/B: spliced acceptance (Ref-A genus batch, hardest sample)

One sample, one protocol (same flags as the original batch: dup-groups +
k25 + flank5000 + cpu 32), run twice. This is the most missing-hit sample in
the genus batch: genes_full 3745/27381, with all 3040 missing loci
zero-placed (re-run with the current binary; the manifest matches the original
batch column for column):

| Run | Wall | Peak memory | full / partial / missing (all zero-placed) | spliced placements |
|---|---:|---:|---|---|
| `--no-spliced` (= the old default) | 12 m 56 s | 48.15 GB | 3745 / 20596 / 3040 | — |
| spliced acceptance (**now the default**) | 12 m 39 s | 48.15 GB | 3658 / 20722 / 3001 | 2638 blocks · 534 contigs (26232 protein queries, 0 records without cs) |

- **Rescued**: missing 3040 → 3001 (−39; flips: missing→full 2,
  missing→partial 37, partial→full 9); 1380 manifest rows gained a `spliced`
  source;
- **Cost inside the noise**: wall 12 m 56 s → 12 m 39 s, peak memory +4 MB —
  the miniprot pass (26232 proteins × 534 contigs) did not lift any stage;
- **Why the rescue is only −1.3% (measured boundary)**: the residual missing
  set here lives at the **contig layer** — 3001 loci have no placeable contig
  at all (reads uncollected / assembly gaps / true deletions). This channel is
  an **acceptor**, not a **recaller**: it picks up assembled-but-zero-placed
  contigs; where a locus has no contig, no protein-level engine can conjure
  sequence from nothing. This is the concrete numerical shape of the
  profile-HMM restart criterion (last section of [references.md](../references.md));
- **full −87 is an honest demotion, not a regression**: all 98 full→partial
  rows simultaneously gained a `spliced` source and lost covered_bp (mean
  −141 bp; one spot-checked locus — ID anonymized — went covered 1776→1496
  while identity rose 0.9758→0.9799; 17/98 were already dup-group members) —
  once the second copy enters, the column vote flips disagreeing columns to N
  and the full gate (covered_frac ≥ 0.9) breaks. That turns a false "single
  consensus over the whole locus" into the truthful two-copy ambiguity;
- **Test data and real data pin different ends**: multi-exon chaining across a
  3700 bp intron-length difference is a capability verified 32/32 by the
  synthetic test; this hardest sample's loss spectrum is dominated by
  contig-layer gaps. Both facts are stated together and neither substitutes
  for the other.

**Dual-track guard at default-ization** (same dataset and flags as the
"Performance" section): the `--no-spliced` track matched all 12 frozen
artifacts — **ALL12** (wall 15 m 29 s / 43.34 GB — the old default path is
byte-for-byte intact); two independent default-track runs matched all 13
artifacts (12 + `spliced.paf`) **byte-identically to each other**, and the
baseline `bench/baseline_refA_spliced.md5` is committed (first run 14 m 50 s /
43.52 GB, inside guard-track noise). On that sample (high-recall end of the
genus batch) spliced ON moved full 20188→20202, partial 5089→5110, missing
2104→2069 (−35; banner 3944 blocks · 731 contigs) — same direction as the
hardest sample, magnitude sample-dependent. The compat arm `--spliced` on the
new binary matched the previous ON-track artifacts **5/5 byte-for-byte**
(proven pure no-op).

## Performance (assembly, measured)

> The performance table below and the initial anchor above were measured before
> default-on, with `--no-dup-groups` (the old default path is still
> byte-reproducible with `--no-dup-groups`); for the A/B with default dup
> grouping on, see the measurements in [dup.md](dup.md). Frozen baselines: the
> old no-grouping track `bench/baseline_refA_local_fast.md5` /
> `bench/baseline_refA_spliced.md5` (matched byte-for-byte with
> `--no-dup-groups`) and the new default track `bench/baseline_refA_dup.md5` /
> `bench/baseline_refA_spliced_dup.md5` (frozen after two-run self-check).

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

**Mixed-pool memory optimization measurements (two parents mixed 1:1, four
haplotypes)**: this batch's counting table has exactly 2^32 slots; the old
`slot_mode` boundary misclassified a full table as "slots do not fit u32" and
made the unitig stage fall back to u64 key sets (64-shard rehash), causing the
transient peak. Same-flags mixed-pool single-run results by step:
1. Fixing the `slot_mode` boundary + releasing `keys`/`visited` earlier:
   VmHWM **141.9 → 99.5 GB** (−42.4 GB); 27 outputs byte-identical;
2. Packed RAM read-cache (2-bit ACGT + sparse exception table / 4-bit fallback,
   decoded into reusable buffers) + concat-after-keys-drop unitig, in-place
   dedup and per-chunk vector shrink: VmHWM **99.5 → 80.6 GB** (−18.9 GB);
   the same 27 outputs still byte-identical;
3. Fixed counting shards = 64 and unitig chunks = 64 (decoupled from `--cpu`;
   deterministic output across thread counts; the 16-thread guards match the
   historical `--cpu 64` frozen baselines ALL12/ALL13/ALL13/ALL14 + ALL5
   byte-for-byte): final 16-thread mixed-pool VmHWM **75.0 GB** (cumulative
   **141.9 → 75.0 GB, −66.9 GB / −47.1%**), count HWM 63.6→45.8 GB, unitig HWM
   141.9→75.0 GB, and ploidy counts unchanged (recalled 8,870 / collapsed 1,933
   / lowdepth 7,190 / absence 3,500 / ambig 6,640). Wall: 60:11 at 16 threads
   (45:31 at 48 threads; different thread counts are not directly comparable).
   The residual peak is dominated by the exact counting table (42.95 GB), the
   packed read cache (~5.5 GB) and unitig temporaries; the existing
   `--read-cache disk` / low-memory approximate backends remain available for
   even lower memory.

# Pangenome mode: panorth / panloci / assembly --species

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/pan.md](../pan.md)


![reseq2gene pangenome mode diagram](../pangenome.svg)

A single reference can only recall what *that* reference can see. Given a few
near-identical genomes from close relatives, the honest move is to let them
serve as each other's evidence: a copy one genome lacks or has collapsed can
be borrowed from another genome's placement evidence at the same pan-locus
(PAV gap-filling + dosage alignment). Three commands:

```bash
reseq2gene panorth --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 -o orth.tsv
reseq2gene panloci --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --orth orth.tsv -o loci.tsv
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --pan-loci loci.tsv -o out
```

- **panorth**: gene-level proteins per species (longest isoform, reusing the
  existing annotation-hierarchy parsing) → pairwise LAST (`lastdb -p` protein
  DB + `lastal -f BlastTab`, the N(N−1)/2 pairs run in parallel) → reciprocal
  best hits (winner takes all: kept only when mutual best, pident ≥ 60 by
  default) → `#pan-orth v1`. We skip jcvi ortholog on purpose: its P98 anchor
  filter zeroes out the evidence on ~3%-divergent relative pairs (falsification
  record in docs/references.md), while RBH needs nothing but LAST.
- **panloci**: union-find over cross-species RBH edges (orth) ∪ within-species
  dup-gang edges (dupscan again, `--dup-backend internal|jcvi`) ∪ orphan genes
  as singleton loci → `#pan-loci v1` (`locus_id species gene seqid lo hi src`)
  + `*.stat.tsv` (PAV view). L-numbering follows a total order of (first
  species input order, seqid, min lo), so the output is **invariant under
  species permutation** (unit-pinned); a single-species input degenerates to
  the dupscan gangs.
- **assembly --species**: Phase A (count → unitig → scaffold) stays
  reference-free and runs once; Phase B builds the canvases species by species
  (k-mer indexes are sharded per species, preserving the globally-unique-count
  semantics); Phase C is cross-species pile-back — when a member covers below
  max(100 bp, body/2) on its own canvas, the canvas body of the best-covered
  (≥ max(100 bp, donor body/2)) *other-species* member of the same locus is
  translated in 5'-anchored, strand-aware fashion and grafted over (still
  N-only fill, no re-alignment), recorded as `dup_share=xspecies` (priority
  shared > xspecies > none > direct); Phase D writes per-species slices
  `out.<sp>.target_*` (byte-shape-compatible with the single-reference
  artifacts — a slice that borrowed nothing is byte-identical) plus the master
  table `out.pan_locus.tsv` (locus × species → gene / share / covered / copy,
  absent = MISSING). A one-element `--species` is sugar for the old
  `--ref/--gff`; the default path is untouched.
- The synthetic end-to-end fixture passes all 22 assertions: the species
  missing a copy borrows one via `dup_share=xspecies` with coverage > 1,000 bp,
  while the well-covered side stays **byte-identical** to its single-reference
  baseline (zero pollution).

Measured (four near-isogenic haplotype genomes, codename Ref-B, each ~300 Mb
/ ~27k genes): panorth across all six pairs takes **1 min 53 s / 7.6 GB peak**,
emitting **122,920 RBH edges**; panloci takes **18.0 s / 0.67 GB**, yielding
**25,189 pan-loci** — **78% (19,654) present in all four haplotypes** (haplotype
pairs are near 1:1, as expected), **22% (5,535) PAV**, 22,791 loci with multiple
members. End to end (one within-lineage sample, all optional features on): the
single-reference baseline takes **13 m 02 s** and the four-canvas pan run
**1 h 48 m** (Phase A still once; as the corrected attribution below shows,
Phase B's wall clock is dominated by one canvas's data-specific purge blowup —
with the `--allele-pair-budget` fuse the same-track rerun takes **41 m 22 s**), both peaking
at the same **33.8 GB** (no pan increment); on the within-lineage canvas slice, missing genes
drop **197 → 29** with placement coverage **+0.82%**, and each slice borrows
back 103–202 genes (manifest counts) — see "Benchmarks · Pangenome A/B" for
the ANNEVO + BUSCO completeness side.

## Canvas pruning: --pan-prune (opt-in)

Now that spliced acceptance is default-on, pan's irreplaceable niche narrows
to **private and high-variation loci**: re-placing loci that are conserved and
already placed on the anchor canvas looks like pure duplicated work.
`--pan-prune` removes that work — the anchor canvas runs in full first, every
other canvas only really runs its differential subset. Note what it can and
cannot save: pruning targets the *redundant re-projection of later canvases*,
while the real-batch breakdown below shows pan's wall clock is dominated by
one canvas's **data-specific purge blowup** (not canvas position) — which is
why this stays opt-in rather than a default:

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \
    --pan-loci loci.tsv --pan-prune --pan-orth orth.tsv -o out
```

- **Binning** (pure function `compute_prune_plan`, unit-pinned): a locus on a
  canvas X ≠ anchor runs in full **iff** any guard trips — X has ≠1 member
  (dosage semantics) / the locus carries a dup edge anywhere (structural
  instability) / the X member has no RBH edge to any anchor member with
  pident ≥ τ (divergent or private — pan's actual job) / the anchor covered
  that locus 0 bp (nothing to borrow). τ = `--pan-prune-pident` (default
  0.95, [0.5,1.0]; `#pan-orth v1` stores pident as a percentage and the
  function converts to a fraction before comparing, boundary inclusive,
  unit-tested);
- **Honest bookkeeping**: pruned loci get `status=unevaluated` rows in that
  canvas's manifest (covered/identity `-`, **≠ missing**: not evaluated, not
  zero-evidence), a `pruned` token in the pan table (`pruned` / `absent` /
  `missing` strictly three-way), and a `pruned_regions` key in the summary
  JSON (self-consistent with the unevaluated row count). Pruned canvases
  physically lack those regions — such a slice = differential subset +
  unevaluated, not a complete canvas; the anchor and unpruned canvases stay
  byte-clean (fixture-wide md5 assertions);
- **Combination boundary**: **hard error** with `--phase` / `--ploidy` — the
  classification layers (0ofN calls, dosage laws) consume complete
  per-canvas placement evidence, and pruned canvases would fabricate fake
  0ofN / dosage. Anchor defaults to the first declared `--species`,
  switchable via `--pan-anchor`; companion flags without `--pan-prune` are
  rejected;
- **Regression**: pruning-off is byte-identical; τ=1.0 (nothing may prune) ≡
  the unpruned run artifact-for-artifact (fixture positive control).
- **Real-batch A/B** (Ref-B four canvases, `--no-spliced` track to isolate the
  pruning variable, all other flags as the 12-11 pan baseline). Bookkeeping:
  fully consistent — RBH edges at pident ≥95%: **99.4%** (122,133/122,920;
  τ=0.95 fits this haplotype batch, default unchanged); the three non-anchor
  canvases prune **86.3% / 88.1% / 88.5%** of their genes (19,368 / 20,071 /
  19,829; anchor 0); `pruned` cells in the pan table match `unevaluated`
  manifest rows 1:1 (59,268 total) and the JSON `pruned_regions` key is
  self-consistent; the OFF arm reproduces the 12-11 baseline **byte-for-byte**
  (33/33 files). Retained-row check (region column excluded): of 31,003 rows
  kept on one non-anchor canvas, 9,352 (30.2%) drift on ≥1 field — pruning changes which
  genes a canvas keeps, so the **region-merge windows (flank 5000) shift** and
  placement/identity/coverage columns follow; verdict transitions net +40
  rows toward *more* complete. "Retained rows byte-identical" only holds when
  the prune set never touches a merged region (the fixture passes exactly
  that way); on real data the honest claim is **equivalent, not byte-equal**.
  Wall clock: off 3 h 54 m 46 s vs on 2 h 24 m 01 s (both peak at 32.24 GB),
  but the 5,445 s gap decomposes as **4,956 s on the anchor canvas** — which
  pruning never touches; both arms run it with identical work, and the OFF arm
  merely sat in a contention window (its target stage: 10,389 s, vs 3,937 s
  on the clean baseline and 5,571 s in the ON arm). The pruning-caused saving
  is the **−613 s (≈ −33%) on non-anchor canvases** — so the wall-clock win
  did **not** materialize globally on this batch.
- **Why the wall clock barely moves — attribution CORRECTED (the earlier
  "~78× first-canvas cold tax" reading was wrong)**: rotating declaration
  order (slowest canvas last) with per-stage timings shows the ~3,937 s
  target cost **follows one specific canvas regardless of position**: it
  contributes 5 tandem-array loci with ≥200k placements each (max 801,383),
  where pairwise allele purge is single-threaded O(n²) and alone burned
  **4,788 s** (~98% of that canvas's target stage); the other three canvases
  ran 51–107 s throughout. "First canvas is expensive" was that canvas
  happening to be declared first. Pruning's domain (redundant later-canvas
  placement) remains the cheap part, so "pruning buys no global wall clock"
  still holds — the lesion is a single canvas's data-specific purge blowup.
  The G6 fix ships two parts: (1) an unconditional **same-set skip** (pairs
  already in one union-find component never run sequence identity — provably
  byte-identical; measured **no standalone gain** here: purge with the fuse
  off took 5,598.8 s, same ballpark as the original 4,788 s), and (2) the
  opt-in **purge fuse** `--allele-pair-budget` (a region exceeding its pair
  budget abandons allele purge and keeps every placement, never deleting on
  timeout; `purge_aborted_regions/placements` recorded in the summary). With
  the fuse at 1e7 on the same command: that canvas's purge **4,788.1 →
  28.1 s**, target **4,867.9 → 88.7 s**, four-canvas wall clock **2 h 04 m →
  41 m 22 s** (sub-hour delivered). Phase A artifacts stay byte-identical;
  every canvas aborted 3–6 regions and downstream placements/purged shift by
  design (largest kept region: 2.69M placements). Default stays 0 = off for
  a measured reason too: two *legitimate* tandem regions of the Ref-A guard
  batch (13,823 placements) hit 1e7, so default-on would break the output
  baseline — the fuse is a scalpel for pathological arrays, not default
  behavior.

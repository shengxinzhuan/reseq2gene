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

### 10-trio pangenome structure-improvement experiment (35×, single reference B vs pan {A,B,C})

Design: 10 trios `((A,B),C)` picked by mash distance from a 13-species
Brassicaceae panel; in each trio B is the focal species (its 35× reads rebuilt
and pair-count checked against the archived `d35x` runs), the control arm is
single-reference B and the test arm is pan `{A,B,C}` (`--pan-loci loci.tsv`),
both with the default flags (`--cpu 16 --miniprot-bin`, k=25 / flank=5000 /
spliced default on). Evaluation projects the reference annotation structure
onto `target_pseudo.fa` (`ref_struct_eval.py`): ORF intact (ATG start, length
multiple of 3, no internal stop, terminal stop), exon mismatch bases,
exact-to-ref transcripts, identical splice dinucleotides.

| Version | ΔORF-intact mean | win / tie / loss (trios) | Δmismatch bp mean | improved trios | Δexact total | Δsplice total |
|---|---:|---|---:|---:|---:|---:|
| initial (pan-loci gang merged wholesale) | −183.6 | 0 / 0 / 10 | +93,663.9 | 0/10 | −587 | −2,251 |
| `dup_groups_for_species` locality split | −3.9 | 0 / 3 / 7 | +4,639.6 | 1/10 | −5 | −64 |
| old default (pan-loci gang) + xspecies sync into `target_pseudo.fa` | +2.30 | 7 / 0 / 3 | −155,168.5 | 10/10 | +10 | +293 |
| **current default**: auto dupscan grouping (same source as single ref) + xspecies sync | **+6.30** | **9 / 1 / 0** | **−167,569.9** | **10/10** | **+15** | **+371** |
| **final**: current default + exon-aware xspecies + ORF gate (10-trio xp4) | **+10.40** | **10 / 0 / 0** | **−230,459.5** | **10/10** | **+24** | **+2,519** |
| **new final**: xspecies CdsN trigger (relaxed high-coverage CDS gaps) + masked ORF gate (10-trio xr_xp) | **+1,119.50** | **10 / 0 / 0** | **−425,218.0** | **10/10** | **+1,360** | **+7,226** |

- **Root cause and fix**: the initial `dup_groups_for_species` merged
  same-seqid pan-locus members tens of Mb apart into one tandem gang, so the
  convex hull in `merge_gang_regions` absorbed whole intervening stretches of
  regions (measured extreme: 965 → 418 regions on the atha canvas); splitting
  by adjacent-member gap > `DupParams::default().window_bp` (500 kb) brought
  ΔORF-intact mean from −183.6 to −3.9 (3 ties) and Δmismatch from +93.7 kb to
  +4.6 kb. Pan measurements earlier in this file (Ref-B pangenome A/B,
  pan-prune, pan-assist A/B) were collected before the canvas grouping default
  switched to auto dupscan (old pan-loci gang; `RESEQ_PAN_DUP_LOCI=1` restores
  it; xspecies→pseudo sync is a later addition).
- **Why xspecies never reached the pseudo-genome before**: Phase C
  xspecies backfill writes only the canvas region consensus (visible in
  manifest / genes / regions), while `target_pseudo.fa` is painted from
  placements plus `fill_pseudo_from_region` only under `--fill-gaps` /
  `--local-assemble` — with default flags borrowed bases never appeared in the
  pseudo-genome, so predictors depending on the pseudo saw no pan gain. A new
  `DupAnnotation::xfill_pos` records the coordinates actually filled by
  xspecies; without `--fill-gaps` / `--local-assemble`, `write_pseudo` syncs
  exactly those coordinates into the primary pseudo (N-only; the second-allele
  pseudo is excluded; a no-op on non-pan paths or runs without xspecies fills,
  output byte-identical).
- **Result**: across the 10 trios, ΔORF-intact mean turned from −3.9 to
  **+2.30** (7 wins / 0 ties / 3 losses: +6 / +4 / −2 / +13 / +2 / +9 / +2 /
  −8 / −4 / +1), exon mismatch improved in **10/10 trios** (mean −155,168.5
  bp), exact-to-ref +10, splice-identical +293; manifest gains equal the fixed
  baseline (full mean +415.3, missing −193.4, xspecies 8,695 genes in total).
  The residual negative trios come from within-canvas dup grouping (pan-loci
  gang vs single-reference auto dupscan); **the current default** now unifies
  pan canvas within-species dup grouping with the single-reference path (auto
  dupscan; backend via `--dup-backend`, disable with `--no-dup-groups`),
  raising the 10-trio ΔORF-intact mean to **+6.30** (9 wins / 1 tie / 0
  losses: +7 / +7 / +1 / +13 / +15 / +16 / +2 / +1 / 0 / +1), with mismatch
  improved in 10/10 trios (mean −167,569.9 bp), exact +15, splice +371; on
  that base the manifest gain is full mean +327.0, missing −194.2, xspecies
  9,074 genes in total (the difference from the +415.3 old-grouping base comes
  from the different control grouping baseline; this row is the same-base
  pure xspecies effect).
- **Ablations (pilot B=ahal)**:
  - `--fill-gaps` base (read-consensus gap filling also reaches the pseudo):
    CTRL 11,721 → CTRL_FG 14,128 (+2,407), mismatch 5,134,926 → 4,496,826
    (−638,100); on CTRL_FG, `pan_fg_auto` (xspecies + auto dupscan grouping)
    14,128 → 14,145 (**+17, 0 lost**), mismatch −112,156 bp, exact 1,121 →
    1,123, splice +54 — the pure net xspecies contribution; the pan-loci
    grouping version `pan_fg` gives 14,150 (29 gained / 7 lost).
  - Default flags + auto dupscan grouping (now the default): pan 11,721
    → 11,728 (+7, 0 lost), mismatch −138,388 bp, exact +1, splice +64; the
    old pan-loci grouping version pan_xp is 11,725 (+4, 4 lost) — the residual
    negative trios in the old table come from this grouping difference.
- **Exon-aware xspecies + ORF gate (this round)**: `xspecies_backfill` now
  projects per exon block with independent 5' anchoring (resetting per block),
  anchors intron blocks half from the 5' end and half from the 3' end, ranks
  donors by receiver CDS ORF quality, and rejects donors that introduce new
  internal stops (prefer N); when every donor is rejected it falls back to
  filling non-CDS positions only. Default-flags pilot (B=ahal): 11,721 →
  11,733 (**+12, 0 lost**; old auto +7), mismatch 5,134,926 → 4,952,044
  (−182,882 bp; old −138,388), exact +1, splice 84,658 → 84,993 (+335; old
  +64); xspecies 758 genes / 793,249 bp. With the ORF-gate non-CDS fallback +
  pseudo-GFF `xspecies_bp=` attribute (xp4/fg4), pilot manifest full gain
  moves +347→+349 and +291→+295, missing −121→−122 and −102→−108, xspecies
  genes 753→769 and 496→537 (intact / mismatch unchanged on the pilot).
- **Final-code full 10-trio results (xp4/fg4; default and `--fill-gaps`, all
  10 trios each)**: the final binary (exon-aware xspecies + ORF gate/non-CDS
  fallback + auto dupscan + pseudo-GFF `xspecies_bp=`) was rerun on all 10
  trios; the single-reference ctrl arms were spot-checked with the final
  binary (21/21 artifact md5-identical to the existing ctrls) and reused.
  - Default track (xp4): ΔORF-intact mean **+10.40**, **10 wins / 0 ties / 0
    losses** (+16 / +12 / +5 / +19 / +23 / +21 / +3 / +2 / +2 / +1),
    Δmismatch mean **−230,459.5 bp** (10/10 improved), Δexact total **+24**,
    Δsplice total **+2,519**; manifest full mean **+305.9**, missing
    **−191.7**, xspecies total **9,004** genes.
  - `--fill-gaps` track (fg4, table below): ΔORF-intact mean **+30.30**
    (**9 wins / 1 tie / 0 losses**: +64 / +44 / +2 / +32 / +88 / +65 / +1 /
    +4 / +3 / 0), Δmismatch mean **−204,634.8 bp** (10/10 improved), Δexact
    total **+33**, Δsplice total **+3,057**; manifest full mean **+341.6**,
    missing **−170.9**, xspecies total **6,604** genes.
  - Versus the earlier default row, mismatch improved from −167,569.9 to
    −230,459.5 bp and splice total from +371 to +2,519, a markedly larger
    structural gain; because the ORF gate prefers N over a bad base, manifest
    full gain is slightly lower (+327.0 → +305.9) — the expected trade-off of
    structure over raw filled bases.
- **New final 10-trio (xr_xp/xr_fg; CdsN trigger + masked ORF gate)**: the
  xspecies receiver trigger is relaxed from low-coverage-only to "low coverage
  or CDS still contains N" (high-coverage genes with small CDS gaps also borrow
  missing CDS); the ORF gate now masks only CDS codons that would introduce a
  new internal stop (leave N, fill the rest) instead of rejecting the whole
  donor/falling back to non-CDS only. All 10 trios were rerun (single-reference
  ctrls reused after final-binary self-check):
  - Default track (xr_xp): ΔORF-intact mean **+1,119.50**, **10 wins / 0 ties /
    0 losses** (+775 / +980 / +379 / +2,500 / +3,091 / +1,385 / +482 / +925 /
    +400 / +278), Δmismatch mean **−425,218.0 bp** (10/10 improved), Δexact
    total **+1,360**, Δsplice total **+7,226**; manifest full mean **+2,948.3**,
    missing **−194.2**, xspecies total **146,366** genes.
  - `--fill-gaps` track (xr_fg, table below): ΔORF-intact mean **+374.00**
    (**10 wins / 0 ties / 0 losses**: +547 / +432 / +92 / +474 / +922 / +508 /
    +89 / +578 / +33 / +65), Δmismatch mean **−310,775.6 bp** (10/10 improved),
    Δexact total **+191**, Δsplice total **+5,838**; manifest full mean
    **+982.9**, missing **−174.9**, xspecies total **35,400** genes.
- **10-trio `--fill-gaps` A/B (final fg4; both arms with `--fill-gaps`)**:

  | Base | ΔORF-intact mean | win / tie / loss (trios) | Δmismatch bp mean | improved trios | Δexact mean | Δsplice mean |
  |---|---:|---|---:|---:|---:|---:|
  | single-ref `--fill-gaps` → pan `--fill-gaps` (final fg4) | **+30.30** | **9 / 1 / 0** | **−204,634.8** | **10/10** | **+3.3** | **+305.7** |
  | single-ref `--fill-gaps` → pan `--fill-gaps` (new final xr_fg) | **+374.00** | **10 / 0 / 0** | **−310,775.6** | **10/10** | **+19.1** | **+583.8** |

  Per-trio ΔORF-intact: +64 / +44 / +2 / +32 / +88 / +65 / +1 / +4 / +3 / 0
  (0 trios lost intact); manifest full mean +341.6, missing −170.9, xspecies
  6,604 genes in total. On the same base, pilot old xspecies gave only +17 /
  −112,156 bp; the pre-fallback 10-trio fill-gaps mean was −204,605.7 bp /
  splice +292.4 (the final build is slightly better).

### pan graph-assist A/B: deferred adjudication (Ref-B four canvases)

Same in-lineage sample reads × the same four-canvas `loci4.tsv` (25,189
pan-loci / 122,920 RBH edges, see [pan.md](pan.md)), with `--no-spliced` +
`--allele-pair-budget 1e7` (aligned with the prune and fuse precedents) and
`--k 25 --flank 5000 --alt-pseudo --max-recall --fill-gaps --local-assemble
--read-cache ram`; 16 threads/arm, two arms concurrent (≤2 jobs). OFF adds
no flag; ON adds `--pan-graph-assist` (default
`--pan-graph-assist-min-len 60`):

| Arm | Wall | Peak RSS | Graveyard ledger | Anchor hits | Readmitted (rows/entries) | N filled |
|---|---:|---:|---:|---:|---:|---:|
| OFF | 55 m 33 s | 24.19 GB | — | — | — | — |
| ON | 1 h 00 m 16 s | 24.20 GB | 730,903 | 28,877 | 16 / 15 | 682 bp |

- **Graveyard ledger composition**: 730,903 cleanup losers — `tip_left`
  320,760 / `tip_right` 186,608 / `bubble_lost` 223,535; lengths 25–338 bp
  (median 36; 728,281 are <100 bp, zero are ≥500 bp) — typical de Bruijn graph
  frayed ends and short bubbles, as expected. 98.9% are shorter than the
  default min-len 60 (691,132 `reject_short`), leaving 39,771 candidates.
- **Low revival rate is a measured boundary (no parameter tuning)**: the
  candidates produced 28,877 `place_contig` anchor hits against the four
  canvases' problem loci (problem regions 191 / 194 / 189 / 165; ≥2 anchors,
  2× dominance), but only **16 rows / 15 entries** (all `bubble_lost`, length
  60–137 bp) passed the "must actually increase covered bases of a previously
  non-full gene body" check and were written back (rolled-back hits append no
  placement): 682 bp total (by declaration-order canvas: 10 rows / 524 bp,
  3 / 96, 1 / 3, 2 / 59). No short tip passes (length + anchor/dominance
  gates); other hits land in flanks or already-covered positions.
- **Manifest impact (15 genes)**: 15 rows carry `panrescue` in `sources`
  (9 / 3 / 1 / 2); 2 of them go partial→full (first canvas), the rest show
  numeric improvements in covered / identity / placements. The four-canvas
  full/partial/missing counts change only on the first canvas (+2 / −2 / 0;
  22066/539/32 → 22068/537/32), the other three are unchanged. Cost is within
  noise: ON 1 h 00 m 16 s vs OFF 55 m 33 s (+8.5%, two arms sharing I/O),
  peak RSS 24.19 → 24.20 GB (+10 MB); Phase A artifacts (contigs /
  scaffolds / scaffold_placements) are byte-identical across arms.
- **P1 dosage gate (expect_copies) drift lands only on regions declared
  multi-copy**: `expect_copies_for_regions` gives 431 / 512 / 495 / 398
  regions with expect ≥2 (~12%). On those regions OFF's allele groups
  5,167 / 4,421 / 4,707 / 5,060 drop to 22 / 20 / 30 / 18 in ON (the remaining
  copy pairs are no longer merged as alleles by the diploid prior — keep
  rather than delete). On expect=1 regions the two arms' allele_groups are
  **identical** (11,532 / 12,074 / 11,851 / 10,495) → no spillover drift. Four
  canvases in total (first-canvas example): allele_groups 16,699 → 11,554,
  purged_placements 16,756 → 11,591, het_sites 57,202 → 39,355, placements
  +5,175; consensus impact is tiny: covered_bp +447 bp in total (including 524
  bp revived), ~1000 manifest rows drift per canvas almost all from placements
  +1..+15 and identity within ±0.02 (rows with any covered_bp change: only
  12 / 6 / 6 / 4), no status regression; dup-related drift rows (`dup_dosage`
  column) 23 / 22 / 23 / 25.
- **Drifting artifact set**: OFF has no `out.pan_graveyard.tsv`, no
  `panrescue` source, no `pan_*` keys (byte-identical to the flag-less
  baseline); ON drifts each canvas's 12 target artifacts plus
  `pan_locus.tsv` / `pan_pseudo.*` / `assembly_stats.json`, while Phase A's
  contigs / scaffolds / scaffold_placements stay byte-identical. Merge
  semantics are "equivalent, not byte-equal" (same phrasing as the prune
  precedent): see the drift boundary in the "Graph-resolution assist" section
  of [pan.md](pan.md).
- **Reproducibility**: an independent second ON run (same flags, 16 threads)
  took 49 m 23 s / 24.31 GB and its 76 artifacts were **md5-identical file by
  file** to the first run (self-check script `work/pan_assist_ab/check_on2.py`);
  the new baseline is frozen at `work/pan_assist_ab/on.md5`. The first run's
  1 h 00 m 16 s includes a window of shared I/O with the concurrent OFF arm, so
  the gap is not semantic drift.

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

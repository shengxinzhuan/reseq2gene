# Pangenome mode: panorth / panloci / assembly --species

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/pan.md](../pan.md)

![reseq2gene pangenome mode diagram](../pangenome.svg)

A single reference can only recall the genes that reference can see. When
several closely related genomes are available, it is more faithful to let them
serve as each other's evidence: a copy that one genome lacks or has collapsed
can borrow placement evidence from other genomes at the same pan-locus (PAV
gap-filling and dosage alignment). In what follows, each reference genome
(with its annotation) is called a "canvas". The mode consists of three
commands:

```bash
reseq2gene panorth --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 -o orth.tsv
reseq2gene panloci --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --orth orth.tsv -o loci.tsv
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 --pan-loci loci.tsv -o out
```

- **panorth**: extract gene-level proteins per species (longest isoform,
  reusing the existing annotation-hierarchy parsing) → pairwise LAST (`lastdb
  -p` protein DB + `lastal -f BlastTab`, N(N−1)/2 pairs in parallel) →
  reciprocal best hits RBH (kept only when mutual best, pident ≥60 by default)
  → `#pan-orth v1` output. We do not depend on jcvi ortholog: its P98 anchor
  filter zeroes out the evidence on ~3%-divergent relative pairs
  (falsification record in [references.md](../references.md)), while RBH needs
  only LAST.
- **panloci**: union-find merging cross-species RBH edges (orth) ∪
  within-species duplicate-gene-group edges (dupscan again,
  `--dup-backend internal|jcvi`) ∪ orphan genes as singleton loci →
  `#pan-loci v1` (`locus_id species gene seqid lo hi src`) + `*.stat.tsv` PAV
  view. L-numbering follows the total order (first-appearing species input
  order, seqid, min lo) and is **invariant under species input order**
  (unit-pinned); single-species input degenerates to dupscan groups.
- **assembly --species**: Phase A (count → unitig → scaffold) is still
  reference-free and runs once; Phase B builds canvases species by species
  (k-mer indexes sharded per species, preserving "globally unique counting"
  semantics; within-canvas dup groups default to the same auto dupscan as
  the single-reference path — backend via `--dup-backend`, disable with
  `--no-dup-groups`; the `--phase` re-extraction also defaults to auto
  dupscan; the old pan-loci within-species Inline grouping (split into local
  clusters at the dupscan window limit `window_bp`, 500 kb) can be restored
  with `RESEQ_PAN_DUP_LOCI=1`); Phase C is
  cross-species pile-back — when a member covers less
  than max(100 bp, body length/2) on its canvas or its CDS still contains N,
  it borrows bases from a
  well-covered (≥ max(100 bp, donor body length/2)) *other-species* member of
  the same locus (still N-only fill, no re-alignment): when both annotations
  have the same strand and the same number of exon blocks, mapping is
  **per-exon** 5'-anchored (independent reset per block, eliminating
  cumulative shifts from intron-length differences between reference
  annotations), and intron blocks are anchored half from the 5' end and half
  from the 3' end (aligning splice sites; unequal exon counts fall back to the
  old whole-body linear shift); high-coverage genes with CDS gaps also borrow
  N-only; donor choice and the ORF gate rank the receiver CDS by ORF quality
  (intact > no-stop/no-start > fewer Ns, coverage as tiebreak) and mask only
  CDS codons that would introduce new internal stops (prefer N, fill the
  rest). Recorded in the manifest as
  `dup_share=xspecies`
  (priority shared > xspecies > none > direct). Borrowed bases are written to
  the canvas region consensus (visible in manifest / `target_genes` /
  `target_regions`) and are synced at the recorded coordinates into
  `target_pseudo.fa` when the pseudo-genome is written (N-only, limited to
  positions actually filled by xspecies; independent of `--fill-gaps` /
  `--local-assemble`; the second-allele pseudo does not include them; on
  non-pan paths or runs without xspecies fills this step is a no-op and the
  output stays byte-identical); gene lines in the pseudo GFF gain an
  `xspecies_bp=` attribute for genes with xspecies fills (auditable borrowed
  base count; line format unchanged without fills). Phase D outputs per-species
  slices `out.<sp>.target_*` (format-compatible with single-reference
  artifacts; a species that borrowed nothing is byte-identical to its
  single-reference result) plus the master table `out.pan_locus.tsv` (locus ×
  species → gene / share / covered / copy, absent = MISSING). A single
  `--species` is equivalent to the old `--ref/--gff`; the default path is
  untouched.
- **Merged pan representative sequences (non-polyploid)**: without `--ploidy`
  the run also writes `out.pan_pseudo.fa` + coordinate table
  `out.pan_pseudo.tsv` (`#pan-pseudo v1`) — one representative sequence per
  pan-locus: the member with the highest covered fraction; ties prefer the
  anchor canvas (default first `--species`, changeable with `--pan-anchor`),
  then species declaration order / gene name. The sequence is the chosen
  member's canvas sample consensus (already includes dup pile-back and
  xspecies backfill), with coordinates = that member's gene body (0-based
  half-open, reference forward). The table carries species/gene/seqid/start/
  end/length/covered_bp/covered_frac/share and member count (loci with no
  available member get `-` fields and no fasta record). Downstream diploid
  workflows can use this single file directly; with `--ploidy` the
  representative views (sub1/sub2) take over.
- **Pan joint polyploidy (`--ploidy-pan`, opt-in)**: with `--ploidy`, contigs get a unique owner canvas by cross-canvas anchors, dosages are combined per pan-locus and alleles are emitted with canvas/gene labels (`out.pan_ploidy.tsv` / `out.pan_ploidy_alleles.fa`) for allopolyploid / multi-reference subgenomes; see [ploidy.md](ploidy.md).
- The synthetic end-to-end test passes all assertions (including pan_pseudo representatives): a species missing a
  copy borrows one via `dup_share=xspecies` with coverage >1,000 bp, while the
  well-covered side stays **byte-identical** to its single-reference baseline
  (no impact).

Measured (four closely related haplotype genomes under the anonymized codename
Ref-B, each ~300 Mb / ~27k genes): panorth over six pairs **1 min 53 s / 7.6 GB
peak**, emitting **122,920 RBH edges**; panloci **18.0 s / 0.67 GB**, yielding
**25,189 pan-loci** — **78% (19,654) present in all four haplotype sets**
(haplotype pairs are near 1:1, as expected), **22% (5,535) PAV**, 22,791 loci
with multiple members. End to end (one within-lineage sample, all features
on): single-reference baseline **13 m 02 s**, four-canvas pan **1 h 48 m**
(Phase A still once; the Phase B wall-clock main cause is not canvas position
but **one canvas's data-specific purge blowup** — attribution correction and
`--allele-pair-budget` fuse below; the same command with the fuse reruns in
**41 m 22 s**), peak memory the same **33.8 GB** in both (no pan increment);
on the within-lineage canvas slice, missing genes **197 → 29**, placed
coverage **+0.82%**, and each of the four slices borrows back 103–202 genes
(manifest counts) — for the completeness side (ANNEVO + BUSCO), see
[bench.md](bench.md) "Pangenome A/B".

## Canvas pruning: --pan-prune (opt-in)

Now that spliced acceptance is on by default, pan's irreplaceable niche
narrows to **private genes and high-variation loci**: for loci that are
conserved and already placed on the anchor canvas, repeating placement on every
canvas looks like pure duplicated work. `--pan-prune` removes exactly that
work — the anchor canvas runs in full first, and the other canvases run only
their differential subset. Note what it saves: **repeated projection on
non-anchor canvases**; the real-batch measurements below (and the attribution
correction) show pan's wall-clock main cause is one canvas's data-specific
purge blowup, not this repetition, which is why pruning is offered as opt-in
and not yet default:

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \
    --pan-loci loci.tsv --pan-prune --pan-orth orth.tsv -o out
```

- **Binning** (pure function `compute_prune_plan`, unit-pinned): for each
  non-anchor canvas X and each locus, **run in full if and only if any
  condition holds** — X has ≠1 member (dosage semantics) / the locus contains
  a dup edge anywhere (structural instability) / the X member has no RBH edge
  with pident ≥ τ to an anchor member (divergent or private — pan's actual
  job) / the anchor canvas covered that locus 0 bp (nothing placed there, the
  other canvas must try). τ is set by `--pan-prune-pident` (default 0.95,
  range [0.5,1.0]; pident in `#pan-orth v1` is a percentage and converted to
  a fraction inside the function before comparison, boundary inclusive,
  unit-tested).
- **Accounting**: pruned loci get `status=unevaluated` rows in that canvas's
  manifest (covered/identity both `-`, **different from missing**: not
  evaluated, not zero evidence); the pan table cell gets the `pruned` token
  (`pruned` / `absent` / `missing` strictly three-way); the summary JSON gains
  a `pruned_regions` key (pruned gene count, consistent with unevaluated row
  count). Pruned canvases' regions.fa does not contain these loci — that slice
  = differential subset + unevaluated, not a complete canvas; anchor and
  unpruned canvases stay byte-identical (full md5 assertions in tests).
- **Combination boundary**: **hard error** with `--phase` / `--ploidy` — the
  classification layers (0ofN calls, dosage rules) need complete per-canvas
  placement evidence; pruned canvases would fabricate fake 0ofN / dosage. The
  anchor defaults to the first `--species` declared and can be changed with
  `--pan-anchor`; companion flags without the main flag error out.
- **Regression**: without pruning everything is byte-identical; τ=1.0 (every
  locus must be kept) means zero pruning and matches the unpruned artifacts
  byte-for-byte (positive control in tests).
- **Real-data A/B** (Ref-B four canvases, `--no-spliced` track to isolate the
  pruning variable, other flags as the 12-11 pan baseline): the bookkeeping
  all lines up — RBH edges with pident ≥95% are **99.4%** (122,133/122,920;
  τ=0.95 fits this haplotype batch, default unchanged); the three non-anchor
  canvases prune **86.3% / 88.1% / 88.5%** of their genes (19,368 / 20,071 /
  19,829; anchor 0), `pruned` cells in the pan table match `unevaluated`
  manifest rows 1:1 (59,268), and JSON `pruned_regions` is consistent; the OFF
  arm's four-canvas full artifacts are **byte-identical** to the 12-11
  baseline (33/33 files). Retained-row check (excluding the region column): of
  31,003 rows kept on one non-anchor canvas, 9,352 (30.2%) differ in at least
  one field — pruning changes the retained gene set, so the **region-merge
  window (flank 5000) changes**, and the verdict distribution shifts by net
  +40 rows toward more complete. "Retained rows byte-identical" holds only
  when the prune set never touches a merge region; on real data the semantics
  are **equivalent, not byte-equal**. Wall clock: off 3 h 54 m 46 s / on
  2 h 24 m 01 s (both peak at 32.24 GB), but of the 5,445 s gap, **4,956 s
  occurs on the anchor canvas** (pruning never touches the anchor; both arms
  run the anchor with the same work, but the OFF arm hit a contention window
  with other users' jobs, its target stage 10,389 s vs the clean baseline
  3,937 s and the on-arm 5,571 s). What pruning really saved is the
  non-anchor canvases' **−613 s (≈ −33%)** — **the global wall-clock win was
  not delivered by pruning in this batch**.
- **Why the wall clock does not drop (attribution corrected; the earlier
  "~78× first-canvas cold tax" reading was a misreading)**: after rotating the
  declaration order (slowest canvas last) and rerunning with per-stage timing,
  the **~3,937 s cost follows one particular canvas regardless of declaration
  position** — it contributes 5 tandem-array loci with ≥200k placements each
  (max 801,383) where pairwise allele purge is single-threaded O(n²) and alone
  burns **4,788 s** (~98% of that canvas's target stage); the other three
  canvases' target stage runs 51–107 s throughout. "First canvas is expensive"
  was just that canvas happening to be declared first. Pruning's domain
  (repeated projection on non-anchor canvases) is the cheap part anyway, so
  "pruning buys no global wall clock" stands; the lesion is re-described as
  **one canvas's data-specific purge blowup**. The fixes (already in the
  current version) are two: (1) same-component skip (unconditional, provably
  byte-equivalent: pairs already in the same component skip sequence
  comparison; **no standalone gain** in this batch — running that canvas's
  purge alone with the fuse off took 5,598.8 s, same order as the original
  4,788 s); (2) the **purge fuse** `--allele-pair-budget` (opt-in: when a single
  region's pair scan exceeds the budget, abandon allele calling for that
  region and keep all placements — keep rather than delete; summary records
  `purge_aborted_regions/placements`); (3) **later performance patch (default
  path byte-equivalent)**: large regions (n ≥ 100k) stream candidate pairs in
  parallel batches (no more single-thread fallback beyond 20M pairs, bounded
  memory), connectivity uses the threshold gate `pair_passes_allele_gate`
  (conservatively aborts shifts that cannot reach the threshold and computes
  the complexity gate only on the best passing shift), and already-same-
  component non-cross-member pairs are skipped early in batches and the serial
  loop, with the fuse kept as the pathological-array safety valve. With the
  fuse @1e7 on the same command:
  that canvas's purge **4,788.1 → 28.1 s**, target **4,867.9 → 88.7 s**,
  four-canvas wall clock **2 h 04 m → 41 m 22 s** (sub-hour achieved); Phase A
  artifacts stay byte-identical, each canvas hits the cap on 3–6 regions,
  keeping all placements shifts placements/purged downstream by design
  (largest kept region: 2.69M placements). Default 0 (off) is also
  measurement-driven: the Ref-A guard batch has 2 legitimate tandem regions
  (13,823 placements) that hit 1e7, so default-on would break the artifact
  baseline; the fuse is a tool for pathological array canvases, not the
  default behavior.

## Graph-resolution assist: deferred adjudication (`--pan-graph-assist`, opt-in)

Phase A graph cleanup (`cleanup.rs`) has only three decision points — the
low-coverage threshold, short-tip removal, bubble merging — and all rely on
the sample's own coverage evidence: the bubble rule ("same left/right
boundaries, similar length, coverage ratio ≥2 drops the low branch") carries
three semantics at once (sequencing error, heterozygosity, paralog
collapse), and a dropped unitig is unrecoverable on the spot. The pan
`loci.tsv` supplies evidence independent of coverage — **expected locus
presence** and **expected copy number**. `--pan-graph-assist` turns cleanup
from "delete now" into "deferred adjudication": losers enter a graveyard
ledger with their reasons; after Phase B, pan's expected presence anchors
the savable ones back onto problem loci, and expected copy numbers tighten
the dosage gate of allele purge.

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species A=A.fa:A.gff3 --species B=B.fa:B.gff3 \
    --pan-loci loci.tsv --pan-graph-assist -o out
```

- **Graveyard ledger**: `cleanup` is replaced by a ledger-carrying version
  with identical verdicts (survivors and their order are element-wise
  identical to the default path; the default path is untouched). The ledger
  records each deleted unitig and its reason: `tip_left` / `tip_right` /
  `bubble_lost` (bubble boundaries `(left,right)` and winner input index).
  Entries shorter than `--pan-graph-assist-min-len` (default 60 bp) are
  `reject_short` and never anchored. The first version is **mutually
  exclusive with `--pan-prune` / `--phase` / `--ploidy`** (hard error, same
  boundary as `--pan-prune`); it needs ≥2 `--species` and `--pan-loci`, and a
  companion flag without its main flag is an error.
- **Problem loci** (pure function `panassist::problem_regions`): a region on
  a canvas where at least one gene (a) is a **member of a pan locus in this
  canvas's species** and (b) is under-covered in the manifest (`missing` /
  `partial`, same semantics as `write_gene_manifest`: covered_frac < 0.9).
  `scope=cross_canvas` means a hit locus has members in ≥2 declared canvases
  (conserved loci); `canvas_member` means only this canvas has members (an
  annotated gene of this canvas, still expected).
- **Anchoring and readmission** (`target::panassist_merge`, after Phase B and
  before the Phase C cross-species pile-back): build a `TargetIndex` on this
  canvas's problem-region subset (same `seed_k=21` / `min_anchors=2` / 2×
  dominance rule as the main DNA channel) and run `place_contig` over the
  graveyard candidates. A hit is registered only if it **actually increases
  covered bases of at least one previously non-full gene body** (resurrection
  is for locus presence, not flank filling; otherwise rolled back, no
  placement appended). Accepted hits append
  `TargetPlacement{source:PanRescue}` to `region.placements` and fill the
  region consensus sequence via `paint_placement` **only into N positions**
  (existing bases untouched, same semantics as xspecies). Phase D then
  computes manifest / pseudo / placements at write time: manifest `sources`
  gains `panrescue` and its `placements` count includes readmitted
  placements; the pseudo placement ordering puts `panrescue` last
  (source_rank=6) and still fills only N; `target_summary.json` gains
  `pan_problem_regions / pan_rescue_placements / pan_rescue_bp /
  pan_rescue_regions` only when assist is on; the pan-level
  `out.assembly_stats.json` gains a `pan_graph_assist` object (totals
  `graveyard/rejects_short/candidates/anchored/readmitted/painted_bp` plus
  `per_species` per-canvas counts).
- **Adjudication table** `out.pan_graveyard.tsv` (`#pan-graveyard v1`):
  columns `ledger_idx reason len cov_mean species region locus verdict
  basis`. Row order: readmitted rows first (canvas declaration order →
  region index → ledger index; `species`=canvas, `region`=1-based,
  `locus`=hit `L{id}` (comma-joined), `verdict=readmitted`,
  `basis={scope}:{status}`, e.g. `cross_canvas:missing`), then the
  un-resurrected rows in ledger order (`reject_short` with `len<min_len`;
  `candidate` with `unanchored`). Fully auditable: every ledger entry
  appears either in a readmitted row or in a tail verdict row.
- **P1 dosage gate (paralog: keep rather than delete)**: `panloci::
  expect_copies_for_regions` computes the cross-canvas expected copy number
  per region (region → gene → pan locus's max deduplicated member count over
  declared canvases; no hit = 1). A region with expected N ≥2 divides the
  allele-purge coverage ceiling by N (`max_cov_frac ÷ N`, the same
  `comparable_pair` gate location as the `--ploidy` scaling) — tandem copy
  pairs that the diploid prior would misjudge as alleles at low/half depth no
  longer swallow each other (tighten only, never relax); N≤1 is byte-identical
  to the off state.
- **Drift semantics and boundaries**: with assist off there is no
  `pan_graveyard.tsv`, no `panrescue` source, no `pan_*` JSON keys, and all
  artifacts are byte-identical to the flag-less run (asserted with md5 in the
  e2e fixture `work/pan_assist_e2e.py`). With assist on, only the affected
  canvas's placements / manifest / pseudo / genes / regions / summary drift
  (`--pan-graph-assist --pan-graph-assist-min-len 100000` produces an
  empty-resurrection arm whose target artifacts are byte-identical to OFF;
  the only difference is the appended `pan_*` JSON keys — a positive control
  in the fixture). The P1 dosage gate changes allele/purged results on
  canvases with declared multi-copy loci (in the fixture the `expect=2`
  region merges two pairs in OFF but only the `expect=1` pair in ON): this is
  intended semantics, not a byte-identity promise.
- **Synthetic e2e fixture** `work/pan_assist_e2e.py`: a k=17 reads-driven
  scenario (a high-depth main branch plus a low-depth side branch Y that the
  bubble rule drops into the ledger; canvas B's only coverable gene `EB` is
  exactly the Y-branch sequence, so OFF is missing / borrows a 27%-identity
  fake sequence via xspecies); in ON the locus is anchored back from the
  graveyard (anchors=511, 531 N filled, identity 1.0000,
  `sources=panrescue`), `missing_regions` 1→0. It also includes a
  `--contigs`-fed `expect_copies=2` dosage-gate positive/negative control
  and 8 mutual-exclusion / companion-flag error assertions.

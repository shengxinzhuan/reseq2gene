# Polyploid locus recall: --ploidy

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/ploidy.md](../ploidy.md)

![reseq2gene polyploid locus recall](../ploidy.svg)

The default pipeline assumes diploidy. Given a declared ploidy `P` (3–16; e.g.
autotetraploids, synthetic polyploids), `--ploidy` performs **allele recall per
gene by default** (gene-level: one locus per gene, evidence split by gene body,
dup_hap attribution first) under `P`: a gene can yield multiple distinguishable
allele copies plus per-copy dosage readings, but it **never over-claims** —
k-mer evidence can prove "how many copies this locus has and how many copies
each distinguishable form has", not "what identical copies look like
separately". Four rules:

1. **Identical sequences are inseparable**: copies with the same consensus
   (including the reference allele) merge into one partition, recorded as
   `collapsed×m` — coverage proves copy number, not per-copy sequence, so the
   same sequence is never duplicated to fake multiple allele types;
2. **Dosage gate**: an independent cluster must satisfy
   `d_i = body-column mean depth ÷ λ̂ ≥ --ploidy-min-dosage` (default 0.6) to
   count as an independent copy. λ̂ is self-calibrated: q75 of body-column
   depths over evidenced loci ÷ P, directly in k-mer coverage units, with no
   need to know the single-copy depth in advance;
3. **No over-reporting**: locus total `> P+0.5` → `ambig`; at most `P`
   clusters, and `Σ round(d) ≤ P`;
4. **Dosage self-consistency (pool-capped)**: if the sum of rounded cluster
   dosages differs from the locus total `round(D)` by ≥2 → the whole locus is
   `ambig`. The portion of the gap that "aligns to the reference allele but
   enters no cluster" is booked in the homologous pool — but at k-mer level one
   cannot distinguish "the reference allele is the intersection of existing
   clusters" from "the reference allele is an independent copy", so the pool
   fills only up to the accounting gap (capped); better to cap than to invent
   a distinguishable copy.

Six verdicts: **paired** (`recalled`, ≥2 distinguishable clusters, sequences
emitted), **homozygous collapse** (`collapsed`), **single form** (`single`),
**missing copies** (`lowdepth`, honestly demoted), **no evidence** (`absence`),
**inconsistent** (`ambig`). `collapsed` and `single` only appear as metadata
rows in `ploidy_top2.tsv` and do not produce FASTA records.
`out.ploidy.tsv` (`#ploidy v1`, 13 columns: per-cluster
`A1:d1.96;A2:d1.96`, locus total dosage, verdict, het-site count,
direct/purged evidence counts, homologous-pool dosage) contains every locus;
`out.ploidy_alleles.fa` (with `--ploidy-all`) contains all allele sequences of
`recalled` loci.

Usage (single reference and pangenome canvases alike — in pan mode a canvas
is only a coordinate anchor; the four rules hold per canvas independently):

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out
reseq2gene assembly reads.fq.gz --species c1=r1.fa:g1.gff --species c2=r2.fa:g2.gff \
    --pan-loci loci.tsv --ploidy 4 -o out   # per-canvas out.<sp>.ploidy.tsv + one global fasta
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 --ploidy-regions -o out
```

- **The representative view is the default output**: `out.ploidy.tsv` (all
  locus verdicts) plus `out.ploidy_top2.tsv` / `out.sub1.fa` / `out.sub2.fa` —
  every paired locus writes one sequence to sub1 and one to sub2, so the two
  fastas have the same record count;
- **Gene-level by default**: one locus per gene; the `region` column and record
  names use gene names (pan: `{sp}_{gene}_Ai`), `start/end` are gene-body
  coordinates. The legacy region-level mode — merged reference regions built at
  assembly time by joining adjacent genes whose flanked intervals overlap (in
  this batch, 28,133 genes merged into 6,465 regions, 1–58 genes each, median
  2) — is available via `--ploidy-regions` (opt-in): `region`/record names go
  back to `locusN` (pan `{sp}_locusN_Ai`) and coordinates to the region window.
  `--ploidy-genes` is now the default and kept as a pure no-op;
- add `--ploidy-all` to also write `out.ploidy_alleles.fa` with all allele
  copies; the legacy `--ploidy-top2` flag is still accepted as a pure no-op;
- Mutually exclusive with `--phase` (cross-canvas exclusive ownership vs
  within-canvas ploidy recall are two independent mechanisms); diploid is the
  default pipeline, so `--ploidy 2` is rejected;
- **Leaves main artifacts untouched**: `--ploidy` changes no bytes of
  `target_*` (only `ploidy_*` keys are appended to the summary JSON); the
  default path is unaffected (ALL12 guard measured).

Measured (synthetic autotetraploid 6-locus test data, 6× reads per copy,
k=25, self-calibrated λ̂ = 5.15; whole run: 0.10 s wall, ≈0.10 GB peak):

| locus | topology | verdict | reading |
|---|---|---|---|
| L1 | block-divergent alleles 2:2 | `recalled` n=2 | 1.96 / 1.96 per copy, het 460 |
| L2 | four haplotypes, one copy each | `recalled` n=4 | Σ dosage 3.91 |
| L3 | four identical copies (= reference) | `collapsed` n=1 | dosage 3.92, zero records in either fasta (rule 1) |
| L4 | divergent allele present in 2/4 copies | `lowdepth` | missing copies honest + pool 1.96 booked |
| L5 | PAV (no anchored evidence) | `absence` | n=0 |
| L6 | 2 divergent + 2 reference-allele copies | `lowdepth` | cluster 1.96 + capped pool 2.96, never n=2 |

The pan test (same tetraploid sample, two byte-identical canvases) passes all
assertions: per-canvas tables match row by row (confirming a canvas is only
a coordinate anchor), the `--ploidy-all` global fasta holds exactly the summed
recalled copies, and the untouched-main-artifacts promise holds byte-for-byte.
The fixture runs gene-level by default; `--ploidy-regions` gives the same
verdicts on the same fixture with only `locusN` naming changed. The capability
boundary is also measured: the cleanup bubble-collapse ratio threshold (2×)
limits the lower bound of recallable minor alleles, and SNP-scattered alleles
shatter into one cluster on the graph — both honestly degrade to
`collapsed×D`, the other side of rule 1 rather than a defect.

## Representative view (default output)

The complete dosage table mainly serves evidence review; routine use only needs
"the most divergent allele pair per locus" — and that is the default output of
`--ploidy` (a pure projection layer — no re-derived evidence, and the promise
of leaving main artifacts untouched holds for `target_*` / `ploidy.*` alike).
Add `--ploidy-all` when all allele copies are needed.

```bash
# default: ploidy.tsv + representative view (ploidy_top2.tsv / sub1.fa / sub2.fa), gene-level
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out

# legacy region-level view (opt-in): region/record names go back to locusN, region-window coordinates
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 --ploidy-regions -o out

# full allele sequences: additionally write ploidy_alleles.fa
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 --ploidy-all -o out
```

Three artifacts:

- `out.ploidy_top2.tsv` (contract `#ploidy-top2 v1`, 17 columns): one row per
  trustworthy verdict — Recalled outputs a pair row (the two alleles with the
  largest column-wise Hamming gap; the reference allele never enters pair
  selection), Collapsed/Single output one row as-is; LowDepth/Absence/Ambig
  are **excluded** — the view carries no untrustworthy conclusions. Original
  A indices are kept so every row reconciles against the main table;
- **`fragmented` column semantics**: `0` = every part of the (pair's)
  representative consensus is connected by zero-mismatch overlaps or read
  linkage (high confidence); `1` = at least one part comes from an "unlinked
  merge" fragment chain, so the consensus may be a mosaic of multiple
  haplotypes/parent blocks and must not be treated as a complete haplotype.
  For high-confidence pairs only, filter `fragmented=0` in `ploidy_top2.tsv`
  (355 / 443 pairs in default / phase runs of this batch).
- `out.sub1.fa` / `out.sub2.fa`: the two sequences of a paired locus, **sub1
  = the side nearer to the reference, sub2 = the farther one**; every paired
  locus writes one sequence to each file, so both fastas have the same record
  count. The orientation
  distance is a per-column Hamming over the consensus grid, scored only where
  both bases are non-N; indels show as N on the grid and are never counted —
  it is a **lower bound on divergence, not alignment pident**. Loci where the
  distance cannot orient the pair are honestly flagged `sub_tie=1` and
  oriented by index.

The honest boundary (printed alike in the fasta header comment, the run banner
and `--help`): sub1/sub2 are **per-locus local labels, not genome-wide phased
sub-genomes**; for accurate sub-genome assignment, build multi-species
single-gene trees from these two sequence sets — local distance evidence ends
here.

Under pan, one merged `out.ploidy_top2.tsv` + `out.sub1.fa`/`out.sub2.fa` is
written (the canvas column and record-name prefixes carry attribution);
per-canvas JSONs get no top2 keys. Single-reference JSONs append
`ploidy_top2_rows` / `ploidy_top2_pairs` / `ploidy_top2_sub_ties`. Add
`--ploidy-all` to write the merged `out.ploidy_alleles.fa` with all allele
copies.

## Real-batch measurements (gene-level default)

Ref-A reference, `--ploidy 4` (representative view, automatic dup grouping and
reference homolog-pool accounting on by default), other flags as the
full-feature batch runs; gene-level default calls one locus per gene across
28,133 genes. Every gene first gets a verdict in the main `ploidy.tsv`; the
representative view turns only trustworthy results into sequences (table from
a 16-thread run under same-machine parallel load; peak-memory optimization is
in [bench.md](bench.md)):

| Batch | Genes examined | Both alleles recovered (paired) | Copies all identical (homozygous, one sequence only) | Some copies missing | No evidence at all | Contradictory readings, no verdict | sub1 / sub2 | wall / peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Two-parent mixed pool (equal mix of both parents' reads; four haplotypes in theory) | 28,133 | 10,670 (37.9%) | 1,933 | 5,390 | 3,500 | 6,640 (23.6%) | 10,670 / 10,670 | 1:08:59 / 75.1 GB |
| Parent sample (diploid; P=4 calibration control) | 28,133 | 1,969 (7.0%) | 11,963 | 2,710 | 1,915 | 9,576 (34.0%) | 1,969 / 1,969 | 37:27 / 34.6 GB |

- **Counting your allele pairs**: read the `verdict` column of `ploidy.tsv`.
  "Paired" (`recalled`) genes have one sequence each in `sub1.fa` / `sub2.fa` —
  mixed pool: 10,670 records in sub1.fa and 10,670 in sub2.fa (one per pair per
  side), parent batch: 1,969 each; "homozygous" (`collapsed`) genes have
  identical copies and yield one consensus, never a sub sequence; "missing
  copies", "no evidence" and "inconsistent" genes yield no sequences either.
- **Why the parent batch has fewer paired and more homozygous loci**: the
  parent itself is diploid, so asking for four copies at `P=4` mostly finds two
  identical ones — the tool does not invent copies and records them honestly as
  homozygous collapse. The mixed pool combines both parents, so copy numbers
  approach four and the paired share rises.
- **Trustworthy orientation**: among non-tie pairs, sub1's distance to the
  reference is strictly smaller than sub2's in 100% of cases (10,637/10,637
  mixed pool, 1,917/1,917 parent batch); ties (`sub_tie`) are 33 in the mixed
  pool and 52 in the parent batch (oriented by index and flagged). Both top2 tables
  reconcile with the main table row by row, and main artifacts are
  byte-identical to runs without `--ploidy`.

### Gene-level calling rules (default)

- **Evidence split**: a region's placements and purged snapshots are assigned
  to genes by body overlap (≥ `min_overlap_bp`) and rebased to the gene start;
  with multiple candidates, dup attribution wins (`DupAnnotation.hap`-matching
  contig belongs exclusively to that member), otherwise the max-overlap gene
  (ties at max shared). Body = gene body (`body_shrink=0`).
- **Same rules**: λ̂ calibration and the four rules/verdicts/consensus/diff_ref
  reuse the region implementation unchanged, only the locus unit changes.
  `ploidy.tsv` keeps `#ploidy v1` / 13 columns with the `region` column = gene
  name and `start/end` = gene body; `ploidy_top2.tsv` `region` column = gene
  name; `sub1.fa`/`sub2.fa` records `{gene}_Ai` (pan `{sp}_{gene}_Ai`);
  `--ploidy-all` `ploidy_alleles.fa` follows the same naming; `ploidy_loci` =
  number of genes.
- **Banner**: an extra line `ploidy: 判定单位=单个基因——{N} 个基因（每个基因一个 locus）`
  (pan: `ploidy[sp]: ...`).
- **Short-gene short-contig evidence gate**: a short gene (body ≤500 bp) with
  no strict evidence (≥60 bp body overlap) may use contigs ≥30 bp that fall
  entirely inside the gene body, with the comparison floor lowered to 30 bp;
  genes with strict evidence keep the old evidence set unchanged, and long
  genes never receive short contigs. λ̂ calibration still uses strict evidence
  only, so verdicts of all other genes stay byte-identical.
- **Local-assembly contig evidence (`--local-assemble`)**: local assembly
  contigs plus coverage form an independent evidence source (also collected
  when `--fill-gaps` already filled all N); in this first version they only
  supplement genes whose strict primary evidence is empty (taking precedence
  over short-contig evidence to avoid double-counting global unitigs). They
  follow the DNA rules for clustering/homologous pool/four rules and are never
  written to `target_*` or main placements. Local-assembly stats still count
  only originally N-containing regions, so non-ploidy artifacts are unchanged.
- **Zero pollution**: only ploidy artifacts and appended JSON keys change;
  `target_*` unchanged.
- **v3 mixed-pool measurement (vs the previous gene-level default)**: recalled
  8,667 → 8,870 (+203), collapsed 1,794 → 1,933, lowdepth 6,814 → 7,190,
  absence 4,526 → 3,500 (−1,026), ambig 6,332 → 6,640; among the 2,423
  baseline `direct:0` genes, 1,244 gained evidence and 1,026 changed verdict
  (203 recalled / 139 collapsed / 376 lowdepth / 308 ambig), the other 218
  remain absence; genes with existing evidence keep their verdicts, λ̂ stays
  8.14, and `target_*` is byte-identical. The parent batch follows the same
  pattern: recalled 1,546 → 1,630 (+84), absence 2,908 → 1,915 (−993), λ̂
  stays 5.44, existing-evidence genes are unchanged, and `target_*` matches.

### Reference homolog-pool accounting (on by default; `--no-ploidy-ref-allele` turns it off)

Under the base four rules, placements matching the reference at ≥0.995
identity enter the homologous pool (`homol` column) but are not automatically
emitted as an independent allele — pool depth may be the conserved intersection
of existing clusters rather than a separate reference-like allele. Reference
homolog-pool accounting is now on by default (`--ploidy-ref-allele` is the
default and kept as a compat no-op; `--no-ploidy-ref-allele` returns to the old
rule-4-only lowdepth behaviour; applies to both gene-level and
`--ploidy-regions`) and only examines loci that would otherwise be called
`lowdepth`:

- Consensus of kept non-reference clusters is compared column-wise with the
  true reference to find **discriminating columns** (both bases callable and
  different). Homologous DNA placements must cover those discriminating columns
  and support the reference base there before a reference-like allele dosage is
  estimated (weighted depth over covered discriminating columns ÷ λ̂).
  Homologous fragments covering only conserved blocks do not count as evidence.
- The estimated dosage must be ≥ `--ploidy-min-dosage`; after adding the
  allele, total locus dosage must lie in `[0.6·P, P+0.5]`, and the capped
  rule-4 consistency check (including the homologous pool) must pass. Then the
  reference-like consensus is added as an independent cluster (its `contigs`
  are the homologous placements; consensus is built in the output stage like
  other alleles), upgrading `lowdepth` to `recalled`; `n_alleles` still obeys
  `≤P`.
- Once consumed as an allele, the `homol` column is left empty (shown as `-`;
  same no-double-count convention as the `pool_only` case). The flag only accepts
  candidates that actually become `recalled` and pass rules 3/4; it never
  turns `lowdepth` into `ambig` and leaves all other verdict paths unchanged.
- **Real-batch A/B (default on vs `--no-ploidy-ref-allele` old four rules)**:
  mixed pool recalled 8,870 → **10,670 (+1,800, +20.3%)**, lowdepth 7,190 →
  **5,390 (−1,800)**; all other verdict counts are unchanged (collapsed 1,933
  / absence 3,500 / ambig 6,640). All 1,800 changed genes are `lowdepth →
  recalled` (no other verdict path changed); `n_alleles` 2/3/4 = 1,537 / 262 /
  1, median dosage 3.8, `homol` consumed and left empty; λ̂ stays 8.14 and
  `target_*` is byte-identical. Parent batch: recalled 1,630 → **1,969 (+339)**,
  lowdepth 3,051 → **2,710 (−341)**, collapsed 11,963 / absence 1,915,
  ambig 9,576, λ̂ stays 5.44, and orientation is 1,917/1,917 strict (52 ties).

### Read-backed reference-allele fallback (`--ploidy-read-ref`, opt-in)

Default reference homolog-pool accounting relies on homologous **contig
placements** covering discriminating columns; when contigs are too fragmented,
or homologous fragments cover only conserved blocks, a single-cluster
`lowdepth` candidate still gets no reference-like allele evidence.
`--ploidy-read-ref` (requires `--ploidy --fill-gaps`, gene-level only, mutually
exclusive with `--ploidy-regions` and `--no-ploidy-ref-allele`) reuses the same
anchored reads during gap filling for a per-column 4-base pileup and provides a
read-backed fallback for such candidates:

- Only candidates that would otherwise be called `lowdepth` are considered
  (exactly one kept cluster with base dosage in `[0.25·P, 0.6·P)`) when the
  contig-based homolog-pool path did not add a reference allele.
- The cluster consensus and true reference are compared at discriminating
  columns and anchored-read pileup counts are read at the corresponding region
  coordinates. Only "clean" columns are used: total depth ≥4, reference base
  ≥2, non-reference consensus base ≥2, each base ≥10% of total depth, and their
  sum ≥80% of total depth; at least 2 such columns and nonzero non-reference
  reads are required. Reference-like dosage is estimated as
  `kept dosage × Σ(reference reads) / Σ(non-reference reads)`; the reference-like
  consensus is built from the homologous contig consensus (N where absent),
  overlay reference bases at selected columns, and fills N columns where the
  non-reference consensus matches the reference (when available).
- Acceptance reuses the same checks as reference homolog-pool accounting:
  dosage ≥ `--ploidy-min-dosage`, total dosage in `[0.6·P, P+0.5]` after adding
  the allele, and capped rule-4 consistency including the homologous pool. It
  only accepts candidates upgraded from `lowdepth` to `recalled`, never changes
  other verdict paths or `lowdepth` to `ambig`, and consumes `homol` to empty in
  the same way.
- **Real-batch A/B (default vs adding `--ploidy-read-ref`)**: mixed pool
  recalled 10,670 → **11,053 (+383, 37.9%→39.3%)**, lowdepth 5,390 →
  **5,007 (−383)**; parent batch recalled 1,969 → **2,112 (+143)**, lowdepth
  2,710 → **2,567 (−143)**. All other verdict counts are unchanged in both
  batches (zero changes to collapsed/absence/ambig); every newly rescued gene is
  `lowdepth → recalled` with `n_alleles=2` and consumed/empty `homol`, median
  dosage 3.72 (mixed pool) / 3.54 (parent), λ̂ stays 8.14 / 5.44, and `target_*`
  and non-ploidy JSON are byte-identical. Under a 16-thread parallel load peak
  memory is unchanged (mixed pool ~74.9 GB, parent ~34.9 GB); without the flag
  the old path runs and artifacts remain byte-identical.

### Read-backed component phasing (`--ploidy-read-phase`, opt-in)

The unlinked-component merge in `ploidy` combines non-overlapping zero-mismatch
components arbitrarily when the assembly is fragmented (mixed-pool N50 35 bp)
and marks them `fragmented`; their consensus can therefore mix blocks from
multiple haplotypes/parents. `--ploidy-read-phase` (requires `--ploidy
--local-assemble`, gene-level only, incompatible with `--ploidy-regions`)
reuses the region-binned localasm reads to add read-backed linkage evidence:

- For long-gene strict-rule DNA placements (≥60 bp), canonical 21-mer seeds are
  indexed every 16 bp along the placement sequence. A read supporting a
  placement by ≥40 bp of contiguous exact match (either strand, including reads
  covering only a contig end) counts as support. Under the same read, linkage
  edges are emitted between adjacent coordinate clusters whose reference
  overlap is <60 bp (the ploidy comparability threshold — exactly the unlinked
  fragments). Edges are region placement index pairs, sorted and deduplicated
  deterministically; localasm logs `相位连锁: regions_with_links=… links=…`.
- Ploidy keeps the original zero-mismatch components and conflict graph
  (placement pairs overlapping with mismatches). A read-link edge is applied
  only when no conflict edge exists between the current components being merged,
  so conflicting components are never collapsed by read linkage. Components
  joined by read links get `fragmented=false`; remaining unlinked components
  still go through the old arbitrary "unlinked merge" and keep
  `fragmented=true`.
- **Same-mode real-batch A/B (`--contigs --links` reusing full contigs, full
  reads participating in gapfill/localasm, 16 threads; control = same mode
  without the flag)**: mixed pool recalled 10,678 → **10,719 (+41)**, ambig
  6,640 → **6,588 (−52)**, collapsed 1,928 → 1,937, lowdepth 5,381 → 5,387,
  absence 3,506 → 3,502; top2 pair rows with `fragmented=0` rise 355 → **443**;
  λ̂ stays 8.14 and `target_*` / non-ploidy JSON are byte-identical. Parent batch
  recalled 1,971 → **1,940 (−31)**, ambig 9,572 → **9,603 (+31)**,
  collapsed/lowdepth/absence essentially unchanged, `fragmented=0` pairs
  274 → **335**, λ̂ stays 5.44. Localasm wall time mixed control/phase
  727.9 s / 723.7 s with unchanged peak memory (reuses binned reads, no extra
  decompression).
- **Parent raw-read phasing evaluation** (full reads of both parents; allele-
  specific canonical 25-mers relative to the other sub allele counted as
  exclusive support only when seen in the matching parent's reads, ≥2 reads;
  clean cross-parent = sub1/sub2 exclusively supported by A/B respectively and
  neither allele mosaic): mixed pool control 1,474/10,669 = **13.8%** → phase
  **1,594/10,708 = 14.9%** (+120 pairs, +1.1 percentage points, +8.1% relative);
  block-level clean cross-parent 9.8% → **10.6%** (1,050 → 1,133 pairs), pairs
  with at least one mosaic allele 75.5% → **74.7%** (8,052 → 7,996).
- **Limitation (measured by diagnostics)**: 957,305 read-link edges were
  produced first (5,637 regions), but 557k entered gene ev, of which 446k were
  skipped because an endpoint belongs to the reference homologous pool (`hom`,
  not clustered), leaving only **104,098 applied component unions** (685,705 →
  581,607 components) — far fewer than the roughly 633k needed to collapse
  ~24 fragments per gene into two alleles; the subsequent old merge still
  reduces 581,607 to 51,801 components (37,803 of them `fragmented`). A 150 bp
  single read can only bridge adjacent fragments; materially improving phasing
  purity needs PE/long-range linkage or emitting only the `fragmented=0`
  high-confidence subset. This flag is an opt-in prototype; the default path
  is unchanged.


### Pan cross-canvas joint polyploid recall (`--ploidy-pan`, opt-in)

Pan `--ploidy` currently treats each canvas as an independent coordinate anchor
and runs the four rules separately with no cross-canvas combination.
`--ploidy-pan` (requires `--ploidy`, multi-canvas `--species` and `--pan-loci`,
gene-level only) instead performs one joint recall at **pan-locus** granularity,
for allopolyploid / multi-reference subgenome scenarios:

- **Contig-owner deduplication**: each contig's placement anchors are summed
  across canvases (including purged snapshots); the canvas with the largest sum
  is its unique owner (a strict tie is shared conserved content and stays
  unowned; globally identical redundant canvases keep only the first one in the
  competition to avoid double-counting; no placement = unowned).
  Each canvas keeps only evidence owned by it (primary placements + purged), so
  shared conserved fragments do not count dosage on multiple canvases; the
  banner reports per-canvas owner counts.
- **Cross-canvas λ̂**: owner-filtered per-gene raw column mean depths are
  computed per canvas; for each eligible pan-locus the member-gene depths across
  canvases are summed (each physical copy belongs to one owner canvas, so the
  sum ≈ total copies × single-copy depth), and q75 over non-zero pan-loci ÷ P is
  used as the common single-copy scale (same formula as single canvas; falls
  back to coverage_peak/2 with <2 non-zero loci).
- **Per-canvas allele extraction**: using the shared λ̂, owner-filtered evidence
  yields all non-reference clusters; a reference-like allele is added only when
  there are no non-reference clusters (homozygous reference-like) or when
  discriminating-column accounting of homologous placements supports reference
  bases (same criterion as default ref-allele), avoiding double-counting
  conserved intersections. **Fragmented-dosage capping**: when short fragmented
  evidence splits one copy into multiple allele clusters, each cluster's dosage
  is its own covered-block mean depth and the sum over-counts the copies; before
  cross-canvas merging, the total dosage of all clusters from each member gene
  is capped at that member's raw column mean depth ÷ λ̂ (the observed copy dosage
  on that canvas; scaled down only when the sum exceeds it), then filtered by
  `--ploidy-min-dosage`. This restores total dosage ≈ observed copies and avoids
  fragment over-counting pushing totals past P+0.5 into an ambig flood. All
  allele clusters from all canvases of a pan-locus are then merged and judged
  once with the dosage gate, rule-3 upper bound (total dosage ≤ P+0.5 and cluster
  count ≤P) and integer self-consistency, producing
  recalled/collapsed/single/lowdepth/absence/ambig; each allele carries a
  `canvas:gene:Ai:dosage` label and the column-voting consensus from its source
  canvas member gene (same consensus convention as existing ploidy).
- **Outputs**: `out.pan_ploidy.tsv` (contract `#pan-ploidy v1`, columns
  `locus_id n_species n_members ploidy verdict n_alleles dosage_total fragmented
  members alleles`, one row per eligible pan-locus) and
  `out.pan_ploidy_alleles.fa` (`recalled` pan-loci, all allele consensus
  records named `pan_L{id}_{canvas}_{gene}_{Ai}` with locus/canvas/gene/allele/
  dosage in the header). This mode does not write per-canvas `ploidy.tsv` or
  the old `ploidy_top2`; the joint table/fasta are authoritative.
  `<out>.<sp>.target_*` and JSON are left untouched.
- **Limits**: only pan-loci with at most one member per canvas participate
  (multi-member copy families are skipped and counted in the banner); local
  assembly extra contigs are not used (would double-count across canvases);
  mutually exclusive with `--ploidy-regions`, `--ploidy-read-ref` and
  `--ploidy-read-phase`; the default pan `--ploidy` path stays byte-identical.
- **Real-batch measurements (two close-species canvases, mixed pool, P=4)**:
  on the 6,106 1:1 strong pan-loci with gene-body 21-mer shared fraction ≤0.50,
  before fragmented-dosage capping recalled was 1,702/6,106 (27.9%) with 3,855
  ambig; after capping recalled is 3,288 (53.8%, above the single-canvas
  baseline 49.1%) with 483 ambig, overall recalled 8,049→10,907 and ambig
  12,177→3,035 at unchanged λ̂=10.63, and median own-ref consensus identity
  0.903→0.934. With `--target-seed-k 25` (matching the 25bp minimum contig
  length), strong recalled reaches 3,811 (62.4%), cross-canvas two-allele calls
  are 52.9% of recalled (21.9% at seed k=21), and median own-ref identity is
  0.961. Offline multi-k separability: the shared≤0.50 1:1 gene count is
  17.6%/37.4%/55.9%/78.7% at k=15/21/25/31, but at k=31 55.3% of contigs
  (40.3% of bp) are shorter than 31bp and cannot anchor, so k=25 is the
  coverage/specificity compromise for this batch.
- **Fixture tests**: synthetic allopolyploid AABB (two canvases spA/spB with 6%
  genome-wide divergence, sample = two A haplotypes + two B haplotypes, P=4,
  full reads): both pan-loci are `recalled n=2`, total dosage 3.80/3.80 (≈4),
  each locus has exactly one `spA` allele and one `spB` allele; consensus
  sequences match the corresponding canvas reference gene bodies 100% on
  non-N columns; identical-canvas control matches per-canvas calls with all
  contigs owned by the first canvas; combinations with `--ploidy-regions` /
  `--ploidy-read-ref` error; all existing ploidy/pan/dup/spliced/phase fixtures
  pass.


### Legacy region-level view: `--ploidy-regions` (opt-in)

With `--ploidy-regions`, calling returns to the legacy unit: merged reference
regions (adjacent genes whose flanked intervals overlap; in this batch 28,133
genes → 6,465 regions, 1–58 genes each, median 2). A region shares one verdict
and a top2 pair can span genes; the `region` column/record names are `locusN`
(pan `{sp}_locusN_Ai`), coordinates are the region window, and the banner
states the region unit. Region-level real-batch comparison (same batch runs,
default dup grouping):

| Batch | Regions examined | Both alleles recovered (paired) | Copies all identical (homozygous, one sequence only) | Some copies missing | No evidence at all | Contradictory readings, no verdict | wall / peak |
|---|---:|---:|---:|---:|---:|---:|---:|
| Two-parent mixed pool | 6,465 | 1,160 (17.9%, covering 2,911 genes) | 182 (2.8%) | 869 | 614 | 3,640 (covering 22,367 genes) | 1:27:04 / 142.2 GB |
| Parent sample | 6,465 | 225 (3.5%, covering 461 genes) | 1,040 (16.1%) | 642 | 402 | 4,156 | 19:59 / 45.8 GB |

- **Mode comparison**: gene-level recalled genes rise from 2,911 to 10,670 in
  the mixed pool (≈3.7×) and from 461 to 1,969 in the parent batch (≈4.3×);
  mixed-pool ambig drops from 22,367 genes (region-level) to 6,640 genes
  (23.6%). Mixing multiple genes in one region was the main loss.
- **Region-level orientation**: mixed pool 1,159/1,159 non-tie pairs strictly
  oriented, 1 tie; parent batch 225/225 all strictly oriented.

### Known difficulties of mixed pools

A two-parent mixed pool carries four haplotypes, so the cDBG branches at every
divergent site: this pool assembled into 62.0 million contigs (N50 35 bp) with
only 0.8% of bases in contigs ≥1 kb (the single-parent batch: 5.8%); each
reference region receives a median of ~2,300 and a mean of ~4,000 contig
placements. The more fragmented the evidence, the harder it is to reconcile
per-cluster dosages with total depth, which conservatively triggers `ambig` —
this means "do not guess when the evidence disagrees", not that the alleles
already separated were called wrong. Note also that automatic coverage-peak
estimation can fail on mixed pools / highly heterozygous samples: old logs
assigned λ=2 (the homozygous single-parent batch λ=16) with 7.76 Gb / 3.86 Gb
genome-size estimates. The cause was the histogram refinement window falling
back to low-count error peaks at counts 2–4 and having no fallback when no
interior peak exists. `hist::analyze` now keeps the refinement floor ≥5 and,
when no interior peak exists, falls back to the solid-region k-mer mean count
(real highly heterozygous diploid sample: λ 2→14, genome estimate 3.86 Gb→552
Mb; single-ref rerun allele groups 0→28,773, candidate het sites 0→115,243,
while manifest full/partial/missing 20,221/6,063/1,849 and assembly contigs
stay unchanged). Check the coverage peak and assembly fragmentation before
interpreting a mixed
pool; repeat arrays are merged first by the default automatic dup grouping
(`--dup-backend jcvi` switches to the external collinearity backend). The
measured effect of default dup grouping is modest (legacy region-level A/B:
mixed pool recalled 1,193→1,160, ambig 3,712→3,640; parent batch recalled
230→225, ambig 4,257→4,156) — evidence fragmentation plus multi-gene region
mixing remained the main cause; the latter is now addressed by default
gene-level calling (mixed-pool recalled genes 2,911 → 10,670, ambig genes
22,367 → 6,640). Assembly fragmentation still leaves 23.6% of genes `ambig`
and remains the main bottleneck.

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
emitted), **homozygous collapse** (`collapsed`, fewer distinct forms than
copies, one consensus emitted), **single form** (`single`, 1 form × P copies),
**missing copies** (`lowdepth`, honestly demoted), **no evidence**
(`absence`), **inconsistent** (`ambig`).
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

Ref-A reference, `--ploidy 4` (representative view and automatic dup grouping
on by default), other flags as the full-feature batch runs; gene-level default
calls one locus per gene across 28,133 genes. Every gene first gets a verdict
in the main `ploidy.tsv`; the representative view turns only trustworthy
results into sequences:

| Batch | Genes examined | Both alleles recovered (paired) | Copies all identical (homozygous, one sequence only) | Some copies missing | No evidence at all | Contradictory readings, no verdict | sub1 / sub2 | wall / peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Two-parent mixed pool (equal mix of both parents' reads; four haplotypes in theory) | 28,133 | 8,870 (31.5%) | 1,933 | 7,190 | 3,500 | 6,640 (23.6%) | 8,870 / 8,870 | 37:41 / 141.9 GB |
| Parent sample (diploid; P=4 calibration control) | 28,133 | 1,630 (5.8%) | 11,963 | 3,051 | 1,915 | 9,574 (34.0%) | 1,630 / 1,630 | 27:03 / 44.3 GB |

- **Counting your allele pairs**: read the `verdict` column of `ploidy.tsv`.
  "Paired" (`recalled`) genes have one sequence each in `sub1.fa` / `sub2.fa` —
  mixed pool: 8,870 records in sub1.fa and 8,870 in sub2.fa (one per pair per
  side), parent batch: 1,630 each; "homozygous" (`collapsed`) genes have
  identical copies and yield one consensus, never a sub sequence; "missing
  copies", "no evidence" and "inconsistent" genes yield no sequences either.
- **Why the parent batch has fewer paired and more homozygous loci**: the
  parent itself is diploid, so asking for four copies at `P=4` mostly finds two
  identical ones — the tool does not invent copies and records them honestly as
  homozygous collapse. The mixed pool combines both parents, so copy numbers
  approach four and the paired share rises.
- **Trustworthy orientation**: among non-tie pairs, sub1's distance to the
  reference is strictly smaller than sub2's in 100% of cases (8,841/8,841 mixed
  pool, 1,588/1,588 parent batch); ties (`sub_tie`) are 29 in the mixed pool
  and 42 in the parent batch (oriented by index and flagged). Both top2 tables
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

### Reference homolog-pool accounting: `--ploidy-ref-allele` (opt-in)

By default, placements matching the reference at ≥0.995 identity enter the
homologous pool (`homol` column) but are not emitted as an independent allele —
pool depth may be the conserved intersection of existing clusters rather than
a separate reference-like allele. `--ploidy-ref-allele` (with `--ploidy`;
works for both gene-level and `--ploidy-regions`, off by default = old
behaviour) only examines loci that would otherwise be called `lowdepth`:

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
- **Mixed-pool measurement (vs default gene-level v3)**: with
  `--ploidy-ref-allele` on, recalled 8,870 → **10,670 (+1,800, +20.3%)** and
  lowdepth 7,190 → **5,390 (−1,800)**; all other verdict counts are unchanged
  (collapsed 1,933 / absence 3,500 / ambig 6,640). All 1,800 changed genes are
  `lowdepth → recalled` (no other verdict path changed); `n_alleles` 2/3/4 =
  1,537 / 262 / 1, median dosage 3.8, `homol` consumed and left empty; λ̂ stays
  8.14, `target_*` is byte-identical, and orientation is 10,637/10,637 strict
  (33 ties); wall/peak 43:52 / 145.4 GB (off: 37:41 / 141.9 GB; the extra time
  is discriminating-column consensus accounting).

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

- **Mode comparison**: gene-level recalled genes rise from 2,911 to 8,870 in
  the mixed pool (≈3.0×) and from 461 to 1,630 in the parent batch (≈3.5×);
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
estimation can fail on mixed pools: this pool was assigned λ=2 (single-parent
batch λ=16) with a 7.76 Gb genome-size estimate (the reference is ~386 Mb).
Check the coverage peak and assembly fragmentation before interpreting a mixed
pool; repeat arrays are merged first by the default automatic dup grouping
(`--dup-backend jcvi` switches to the external collinearity backend). The
measured effect of default dup grouping is modest (legacy region-level A/B:
mixed pool recalled 1,193→1,160, ambig 3,712→3,640; parent batch recalled
230→225, ambig 4,257→4,156) — evidence fragmentation plus multi-gene region
mixing remained the main cause; the latter is now addressed by default
gene-level calling (mixed-pool recalled genes 2,911 → 8,870, ambig genes
22,367 → 6,640). Assembly fragmentation still leaves 23.6% of genes `ambig`
and remains the main bottleneck.

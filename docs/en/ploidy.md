# Polyploid locus recall: --ploidy

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/ploidy.md](../ploidy.md)

![reseq2gene polyploid locus recall](../ploidy.svg)

The default pipeline assumes diploidy. Given a declared ploidy `P` (3–16; e.g.
autotetraploids, synthetic polyploids), `--ploidy` performs **per-region allele
recall** under `P` — a "region" is the interval formed at assembly time by
merging adjacent genes whose flanked intervals overlap (in this batch, 28,133
genes merged into 6,465 regions, 1–58 genes each, median 2): a region can yield
multiple distinguishable allele copies plus per-copy dosage readings, but it
**never over-claims** — k-mer evidence
can prove "how many copies this locus has and how many copies each
distinguishable form has", not "what identical copies look like separately".
Four rules:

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
```

- **The representative view is the default output**: `out.ploidy.tsv` (all
  region verdicts) plus `out.ploidy_top2.tsv` / `out.sub1.fa` / `out.sub2.fa`
  — every paired region writes one sequence to sub1 and one to sub2, so the
  two fastas have the same record count;
- add `--ploidy-all` to also write `out.ploidy_alleles.fa` with all allele
  copies; `--ploidy-genes` (opt-in) switches to **gene-level** calling: one
  locus per gene (evidence split by gene body, dup_hap attribution first),
  same contracts with gene names in the region column / record names (see
  "Gene-level representative view" below); the legacy `--ploidy-top2` flag is
  still accepted as a pure no-op;
- Mutually exclusive with `--phase` (cross-canvas exclusive ownership vs
  within-canvas ploidy recall are two independent mechanisms); diploid is the
  default pipeline, so `--ploidy 2` is rejected;
- **Leaves main artifacts untouched**: `--ploidy` changes no bytes of
  `target_*` (only `ploidy_*` keys are appended to the summary JSON); the
  default path is unaffected (ALL12 guard measured);
- in pan mode, allele record names carry the `{sp}_locusN_Ai` canvas prefix,
  and coordinates/seqid use each canvas's own.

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
recalled copies, and the untouched-main-artifacts promise holds byte-for-byte. The
capability boundary is also measured: the cleanup bubble-collapse ratio
threshold (2×) limits the lower bound of recallable minor alleles, and
SNP-scattered alleles shatter into one cluster on the graph — both honestly
degrade to `collapsed×D`, the other side of rule 1 rather than a defect.

## Representative view (default output)

The complete dosage table mainly serves evidence review; routine use only needs
"the most divergent allele pair per region" — and that is the default output of
`--ploidy` (a pure projection layer — no re-derived evidence, and the promise
of leaving main artifacts untouched holds for `target_*` / `ploidy.*` alike).
Add `--ploidy-all` when all allele copies are needed.

```bash
# default: ploidy.tsv + representative view (ploidy_top2.tsv / sub1.fa / sub2.fa)
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out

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
- `out.sub1.fa` / `out.sub2.fa`: the two sequences of a paired region, **sub1
  = the side nearer to the reference, sub2 = the farther one**; every paired
  region writes one sequence to each file, so both fastas have the same record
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

Real-batch measurements (Ref-A reference, `--ploidy 4` (representative view
and automatic dup grouping on by default), other flags as the full-feature
batch runs; 28,133 genes merged
into 6,465 regions under the flank rule). Every region first gets a verdict in
the main `ploidy.tsv`; the representative view turns only trustworthy results
into sequences:

| Batch | Regions examined | Both alleles recovered (paired) | Copies all identical (homozygous, one sequence only) | Some copies missing | No evidence at all | Contradictory readings, no verdict |
|---|---:|---:|---:|---:|---:|---:|
| Two-parent mixed pool (equal mix of both parents' reads; four haplotypes in theory) | 6,465 | 1,160 (17.9%) | 182 (2.8%) | 869 | 614 | 3,640 |
| Parent sample (diploid; P=4 calibration control) | 6,465 | 225 (3.5%) | 1,040 (16.1%) | 642 | 402 | 4,156 |

- **Counting your allele pairs**: read the `verdict` column of `ploidy.tsv`.
  "Paired" (`recalled`) regions have one sequence each in `sub1.fa` /
  `sub2.fa` — mixed pool: 1,160 records in sub1.fa and 1,160 in sub2.fa (one
  per pair per side), parent batch: 225 each. Those paired regions cover
  **2,911 genes** (mixed pool) / **461** (parent batch) — the same genes are
  represented in both sub1 and sub2 by one allele sequence per region, rather
  than genes being split between the two files; "homozygous" (`collapsed`)
  regions have identical copies and yield one consensus, never a sub
  sequence; "missing copies", "no evidence" and "inconsistent" regions yield
  no sequences either.
- **Why the parent batch has fewer paired and more homozygous loci**: the
  parent itself is diploid, so asking for four copies at `P=4` mostly finds two
  identical ones — the tool does not invent copies and records them honestly as
  homozygous collapse. The mixed pool combines both parents, so copy numbers
  approach four and the paired share rises.
- **How to check that these numbers are trustworthy** (technical detail for
  review): among paired loci, sub1's column-wise distance to the reference is
  strictly smaller than sub2's in all cases (1,159/1,159 mixed pool, 225/225
  parent batch); the only tie is one mixed-pool locus, oriented by index and
  flagged `sub_tie=1`; both top2 tables reconcile with the main table row by
  row, and main artifacts are byte-identical to the runs without `--ploidy`.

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
measured effect of default dup grouping is modest (mixed pool recalled
1,193→1,160, ambig 3,712→3,640; parent batch recalled 230→225, ambig
4,257→4,156; old values from the no-grouping A/B) — evidence fragmentation
plus region-level mixing, not repeat mixing, remains the main cause.
Per-gene calling with dup-member evidence assignment is now available as
`--ploidy-genes` (opt-in): mixed-pool recalled genes 2,911 → 8,667 and ambig
genes 22,367 → 6,332 (see "Gene-level representative view").

## Gene-level representative view: `--ploidy-genes` (opt-in)

By default `--ploidy` calls per merged reference region (adjacent genes share a
verdict and a top2 pair can span genes). With `--ploidy-genes` each gene
becomes its own locus:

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
- **Opt-in**: the default region path is byte-identical; `--ploidy-genes` only
  changes ploidy artifacts and appended JSON keys, `target_*` unchanged.

Real-batch measurements (Ref-A, default dup grouping + `--ploidy-genes`; versus
region-level `--ploidy 4`):

| Batch | Mode | Rows | recalled | collapsed | lowdepth | absence | ambig | sub1 / sub2 | wall / peak |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Two-parent mixed pool | region-level (default) | 6,465 regions | 1,160 (covering 2,911 genes) | 182 | 869 | 614 | 3,640 (covering 22,367 genes) | — | 1:27:04 / 142.2 GB |
| Two-parent mixed pool | gene-level | 28,133 genes | **8,667 (30.8%)** | 1,794 | 6,814 | 4,526 | **6,332 (22.5%)** | 8,667 / 8,667 | 50:56 / 140.7 GB |
| Parent sample | region-level (default) | 6,465 regions | 225 (covering 461 genes) | 1,040 | 642 | 402 | 4,156 | — | 19:59 / 45.8 GB |
| Parent sample | gene-level | 28,133 genes | **1,546 (5.5%)** | 11,663 | 2,746 | 2,908 | **9,270 (33.0%)** | 1,546 / 1,546 | 26:42 / 44.3 GB |

- **Signal**: recalled genes rise from 2,911 to 8,667 in the mixed pool (≈3.0×)
  and from 461 to 1,546 in the parent batch (≈3.4×); mixed-pool ambig drops from
  22,367 genes (region-level) to 6,332 genes (22.5%). Mixing multiple genes in
  one region was the main loss.
- **Orientation self-consistency**: among non-tie pairs, sub1's distance is
  strictly smaller than sub2's in 100% of cases (8,647/8,647 mixed pool,
  1,515/1,515 parent batch); ties (`sub_tie`) are 20 in the mixed pool and 31
  in the parent batch (oriented by index and flagged).
- **Zero pollution**: `target_*` is byte-identical to runs without
  `--ploidy-genes`; gene-level only changes ploidy artifacts and appended JSON
  keys.

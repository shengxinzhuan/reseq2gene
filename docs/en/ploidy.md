# Polyploid locus recall: --ploidy

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/ploidy.md](../ploidy.md)

![reseq2gene polyploid locus recall](../ploidy.svg)

The default pipeline assumes diploidy. Given a declared ploidy `P` (3–16; e.g.
autotetraploids, synthetic polyploids), `--ploidy` performs **per-locus allele
recall** under `P`: a locus can yield multiple distinguishable allele copies
plus per-copy dosage readings, but it **never over-claims** — k-mer evidence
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
`out.ploidy_alleles.fa` contains only the allele sequences of `recalled` loci.

Usage (single reference and pangenome canvases alike — in pan mode a canvas
is only a coordinate anchor; the four rules hold per canvas independently):

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out
reseq2gene assembly reads.fq.gz --species c1=r1.fa:g1.gff --species c2=r2.fa:g2.gff \
    --pan-loci loci.tsv --ploidy 4 -o out   # per-canvas out.<sp>.ploidy.tsv + one global fasta
```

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
| L3 | four identical copies (= reference) | `collapsed` n=1 | dosage 3.92, zero fasta records (rule 1) |
| L4 | divergent allele present in 2/4 copies | `lowdepth` | missing copies honest + pool 1.96 booked |
| L5 | PAV (no anchored evidence) | `absence` | n=0 |
| L6 | 2 divergent + 2 reference-allele copies | `lowdepth` | cluster 1.96 + capped pool 2.96, never n=2 |

The pan test (same tetraploid sample, two byte-identical canvases) passes all
12 assertions: per-canvas tables match row by row (confirming a canvas is only
a coordinate anchor), the global fasta holds exactly the summed recalled
copies, and the untouched-main-artifacts promise holds byte-for-byte. The
capability boundary is also measured: the cleanup bubble-collapse ratio
threshold (2×) limits the lower bound of recallable minor alleles, and
SNP-scattered alleles shatter into one cluster on the graph — both honestly
degrade to `collapsed×D`, the other side of rule 1 rather than a defect.

## Representative view: `--ploidy-top2` (opt-in)

The complete dosage table mainly serves evidence review; if you only want
"the most divergent allele pair per locus" for downstream analysis, add
`--ploidy-top2` (requires `--ploidy`; a pure projection layer — no re-derived
evidence, and the promise of leaving main artifacts untouched holds for
`target_*` / `ploidy.*` alike):

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff \
    --ploidy 4 --ploidy-top2 -o out
```

Three artifacts:

- `out.ploidy_top2.tsv` (contract `#ploidy-top2 v1`, 17 columns): one row per
  trustworthy verdict — Recalled outputs a pair row (the two alleles with the
  largest column-wise Hamming gap; the reference allele never enters pair
  selection), Collapsed/Single output one row as-is; LowDepth/Absence/Ambig
  are **excluded** — the view carries no untrustworthy conclusions. Original
  A indices are kept so every row reconciles against the main table;
- `out.sub1.fa` / `out.sub2.fa`: the two sequences of a pair locus, **sub1 =
  the side nearer to the reference, sub2 = the farther one**. The orientation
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
`ploidy_top2_rows` / `ploidy_top2_pairs` / `ploidy_top2_sub_ties`.

Real-batch measurements (Ref-A reference, `--ploidy 4 --ploidy-top2`, other
flags as the full-feature batch runs; 28,133 genes merged into 6,621 regions
under the flank rule). Every region first gets a verdict in the main
`ploidy.tsv`; the top2 view turns only trustworthy results into sequences:

| Batch | Loci examined | Both alleles recovered (paired) | Copies all identical (homozygous, one sequence only) | Some copies missing | No evidence at all | Contradictory readings, no verdict |
|---|---:|---:|---:|---:|---:|---:|
| Two-parent mixed pool (equal mix of both parents' reads; four haplotypes in theory) | 6,621 | 1,193 (18.0%) | 195 (2.9%) | 891 | 630 | 3,712 |
| Parent sample (diploid; P=4 calibration control) | 6,621 | 230 (3.5%) | 1,063 (16.1%) | 650 | 421 | 4,257 |

- **Counting your allele pairs**: read the `verdict` column of `ploidy.tsv`.
  "Paired" (`recalled`) loci have one sequence each in `sub1.fa` / `sub2.fa`
  (1,193 pairs in the mixed pool, 230 in the parent batch); "homozygous"
  (`collapsed`) loci have identical copies and yield one consensus, never a
  sub sequence; "missing copies", "no evidence" and "inconsistent" loci yield
  no sequences either.
- **Why the parent batch has fewer paired and more homozygous loci**: the
  parent itself is diploid, so asking for four copies at `P=4` mostly finds two
  identical ones — the tool does not invent copies and records them honestly as
  homozygous collapse. The mixed pool combines both parents, so copy numbers
  approach four and the paired share rises.
- **How to check that these numbers are trustworthy** (technical detail for
  review): among paired loci, sub1's column-wise distance to the reference is
  strictly smaller than sub2's in all cases (1,192/1,192 mixed pool, 230/230
  parent batch); the only tie is one mixed-pool locus, oriented by index and
  flagged `sub_tie=1`; both top2 tables reconcile with the main table row by
  row, and main artifacts are byte-identical to runs without `--ploidy-top2`.

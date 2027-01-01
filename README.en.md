# reseq2gene — related-species-guided coding-region recruitment and gene prediction

> 🌐 The canonical README is the Chinese [`README.md`](README.md) (updated
> first); this file is its English translation.
> 本文件是中文版 `README.md` 的英文译文，中文版为优先版本。

`reseq2gene` reconstructs coding-region sequences from Illumina reads of a
resequenced sample and reports them in the coordinate system of a closely
related species' reference genome.

Inputs:

- Illumina reads of the sample (single- or paired-end FASTQ; `.gz` is
  decompressed automatically);
- a closely related species' reference genome FASTA and gene annotation
  (GFF/GTF).

The workflow has two steps:

1. **assembly (required)**: the reads are first assembled de novo into contigs
   — the reference is not used at this stage. Each contig is then located on
   the annotated gene regions of the reference using three complementary lines
   of evidence: reference-unique DNA k-mers, protein anchors, and (by default)
   miniprot spliced alignment. The output is a sample pseudo-genome
   (`target_pseudo.fa`, in reference coordinates, with N where no reads cover
   the position) plus per-gene sequences.
2. **predict (optional)**: a sample-specific Augustus model is trained on
   conservative, complete genes of the sample and then used to predict gene
   structures across the pseudo-genome (GFF3/GTF). `target_pseudo.fa` is
   standard FASTA and can be handed to other gene predictors instead.

`reseq2gene` is not a whole-genome de novo assembler: the reference genome and
annotation are required inputs, output coordinates match the reference genome,
and only coding regions the reference can guide to are covered.

![reseq2gene architecture](docs/architecture.svg)
*Architecture diagram (labels in Chinese).*

## Advantages, and how we differ from Easy353

The usual point of comparison is **Easy353** (Zhang et al., *Mol Biol Evol*
2022, doi:[10.1093/molbev/msac261](https://doi.org/10.1093/molbev/msac261),
[github.com/plant720/Easy353](https://github.com/plant720/Easy353)): it also
recruits sequences from resequencing reads with a related-species reference,
but the goals differ — Easy353 recovers only the 353 low-copy nuclear
Angiosperms353 markers for phylogenomics, whereas `reseq2gene` targets the
full annotated coding space, reports coordinates aligned to the reference
genome, and can additionally deliver sample-specific gene structures. Key
features:

- **Assembly is determined by reads; the reference is only used for
  placement**: contigs are built from reads alone, and the reference neither
  participates in assembly nor joins segments that the reads do not support;
  `target_placements.tsv` / `target_alleles.tsv` record each contig's anchors,
  orientation and vote counts for direct inspection;
- **Full annotation scope**: recruitment follows the user's GFF/GTF gene by
  gene (measured: 27,381 genes, 482 pseudo-chromosome records / 356 MB), not
  limited to a fixed marker panel;
- **Protein anchors reduce sensitivity to phylogenetic distance**: the second
  channel indexes amino-acid k-mers from the translated reference CDS (default
  5 aa; at least 2 anchors per contig are required). Synonymous substitutions
  do not change the amino-acid sequence, so sequences that have diverged at
  the DNA level can still be recognized at the protein level — much like
  recognizing conserved domains instead of aligning whole sequences.
  Recruitment success is therefore less sensitive to sample–reference
  divergence than DNA k-mer methods alone, reducing the systematic bias of
  "all near hits, no far hits";
- **Default-on miniprot spliced acceptance**: the third channel runs miniprot
  on contigs that the first two channels failed to place, locating them on the
  genome through spliced protein alignment. This matters most under
  within-genus divergence (about 10–25% point divergence) and for multi-exon
  genes, where the first two channels' anchors tend to break: miniprot places
  the contigs as gap-free splice blocks into the same placement result. On
  the hardest measured sample, missing genes dropped from 3,040 to 3,001 and
  2,638 splice blocks were accepted, with wall time and memory within noise
  (12 m 56 s → 12 m 39 s, +4 MB; see [docs/en/bench.md](docs/en/bench.md),
  "Within-genus acceptance A/B", for the exact framing). `--no-spliced` turns
  the channel off; the opted-out artifacts are byte-identical to the
  pre-default path. This channel can only reuse contigs that were already
  assembled — where no contig exists at a locus, no protein-level method can
  conjure sequence;
- **Default-on indel-aware piecewise projection**: DNA placements are split at
  anchor-offset indel positions into colinear blocks before projection, avoiding
  contig-tail frame shifts and artificial duplications/deletions when adjacent
  contigs are stitched (`--no-indel-aware-paint` restores legacy projection);
- **Coordinates match the reference**: the pseudo-genome inherits the
  reference chromosome frame, so predictions can be compared against, traced
  to, and merged with the reference annotation directly;
- **Decoupled prediction**: the same `target_pseudo.fa` can go to the built-in
  CPU Augustus self-training, or ANNEVO / Helixer / Tiberius (GPU), or
  miniprot / exonerate (protein projection);
- **Diploid-aware**: built-in allele grouping and redundant-clone cleaning;
  `--alt-pseudo` outputs a second allele-specific pseudo-chromosome set;
- **Implementation**: single Rust binary, fully parallel; all dependency
  versions pinned by conda.

Differences across the shared steps (related-species guidance → read
recruitment → target sequences):

| Dimension | Easy353 | reseq2gene |
|---|---|---|
| Goal | 353 nuclear markers (phylogenomics) | full annotated coding space + optional gene structures |
| Reference form | gene-level orthologous CDS (from Kew ToL or user-supplied); no genome or annotation | reference genome FASTA + GFF/GTF (required) |
| Recruitment | exact 31-mer hash filtering of reads → per-locus greedy assembly (41-mer, weighted by reference position; not a standard weighted dBG) | global cDBG assembly → three-channel placement: DNA unique k-mers, protein anchors, miniprot spliced acceptance (on by default) |
| Divergence tolerance | relies on exact k-mer matches; sensitivity drops first as divergence grows | peptide-level domain-style recognition + miniprot spliced alignment (default-on); still places at ~10–25% within-genus point divergence |
| Output | per-gene sequences | reference-coordinate pseudo-genome + manifest (+ optional GFF3/GTF) |
| Diploid/alleles | none (single consensus) | allele grouping / cleaning / second allele pseudo-chromosome set |
| Implementation & performance | multithreaded Python (authors report <30 min, <10 GB per sample) | single Rust binary; counting, bucketing, assembly and placement all parallel |

If all you need is "353 markers for phylogenomics", Easy353 is lighter and
more focused; if you need sample-specific coding sequences and gene structures
in reference coordinates, that is the problem `reseq2gene` addresses.

## Latest protein-delivery results

On a panel of **13 single-reference reconstruction samples at 30× depth**
(reported here only as panel aggregates, without sample identities), keeping the
downstream ANNEVO → `gffread -M -y` → BUSCO protein protocol unchanged
(`embryophyta_odb10`, 1,614 markers), the original baseline is compared with the new default combination
(`--indel-aware-paint` + `--fill-gaps`):

| Metric | Original baseline | `--indel-aware-paint` + `--fill-gaps` | Reference-annotation protein ceiling |
|---|---:|---:|---:|
| Panel mean protein BUSCO Complete (C) | 87.25% | **94.52%** (+7.27 pp) | 97.65% |
| Mean single-copy Complete (S) | 84.92% | **90.98%** | 91.65% |
| Samples improved / regressed | — | **13 / 0** | — |
| Samples with protein C > 90% | 5 / 13 | **12 / 13** (per-sample gain +0.7 to +13.2 pp) | — |

`--indel-aware-paint` is now **on by default** in both the CLI and
`TargetParams::defaults()`; `--fill-gaps` and `--local-assemble` are also **on by default in single-reference `assembly`** (`--no-fill-gaps` / `--no-local-assemble` disable; pan canvases require them explicitly). `--local-assemble` adds another +0.1 to +0.7 pp protein C on the four checked samples; full 13-sample rerun pending. Opt-in `--fill-self-anchor`
(self-anchored iterative gap filling; mutually exclusive with `--phase`) and
`--fill-ref-bait` are also available; see [docs/en/assembly.md](docs/en/assembly.md).
Note that reference samples differ in their natural BUSCO duplication (D)
fraction, so panel results are best read with C and S together.

An **opt-in fallback post-process `--polish-reads`** is also available (off by
default; most samples do not need it): it realigns `target_pseudo.fa` to real
reads and fixes residual SNPs/small indels with samtools consensus, writing a
separate `out.target_predict.fa` (the original coordinate contract is
unchanged). Use it only as a fallback when default-flow protein BUSCO remains
low or for highly fragmented/repetitive assemblies such as polyploids/WGD. The
default aligner is `minibwa` (`--polish-aligner minimap2` switches back). On an
anonymous 30× highly fragmented/polyploid hard sample, protein BUSCO C went
from 86.4% to 91.6% (minimap2) / 91.0% (minibwa), with end-to-end polishing
about 35 min for minibwa (vs 48 min for minimap2). External dependencies are
kept out of the main environment in `environment-polish.yml` (`conda env create
-f environment-polish.yml`, then `PATH=$CONDA_PREFIX/envs/reseq2gene-polish/bin:$PATH
reseq2gene assembly ... --polish-reads`); see [docs/en/assembly.md](docs/en/assembly.md).

## Installation and quick start

Dependency versions are pinned by `environment.yml` and `Cargo.lock`:

```bash
./scripts/install.sh
conda activate reseq2gene
reseq2gene --help
```

Basic usage:

```bash
# paired-end reads: assemble, place, and output gene-region sequences + pseudo-genome
# (duplicate-gene grouping runs automatically by default: internal backend;
#  --dup-backend jcvi switches backend, --no-dup-groups turns it off,
#  --dup-groups FILE overrides)
reseq2gene assembly reads_R1.fq.gz reads_R2.fq.gz \
    --ref near_species.fa --gff near_species.gff3 -o out

# optional: gene-structure prediction
reseq2gene predict out --ref-gff near_species.gff3
```

With `-o out` (an output prefix), the main outputs are:

| File | Content |
|---|---|
| `out.target_genes.fa` | the sample sequence for each reference gene |
| `out.target_pseudo.fa` | pseudo-genome with sample sequences filled in at reference coordinates |
| `out.target_placements.tsv` | per-contig placement details: region, orientation, anchor count, source |
| `out.target_gene_manifest.tsv` | per-gene coverage status and sequence source (plus dup-grouping columns) |
| `out.dup_groups.tsv` | default automatic dup-grouping detail (not written when `--dup-groups` is given) |

The full output list and parameters are in [docs/en/assembly.md](docs/en/assembly.md);
installation details are in [docs/en/install.md](docs/en/install.md).

After a run, two files tell you how well it went:

- `target_gene_manifest.tsv`: one row per reference gene; the `status` column is
  the outcome — **complete** (`full`, ≥90% covered), **incomplete** (`partial`,
  some sequence recovered), **not recovered** (`missing`, no sample sequence);
- With `--ploidy`, `ploidy.tsv` gives every locus a verdict — **paired**
  (`recalled`, at least two distinguishable allele clusters), **homozygous
  collapse** (`collapsed`), **single form** (`single`), **missing copies**
  (`lowdepth`), **no evidence** (`absence`), **inconsistent** (`ambig`,
  contradictory readings, no verdict). Only `recalled` loci emit allele
  sequences: the default representative view takes one into `sub1.fa` and one
  into `sub2.fa` (both files have the same record count); add `--ploidy-all` to
  additionally write `ploidy_alleles.fa` with every allele copy. `collapsed` and
  `single` only appear as metadata rows in `ploidy_top2.tsv` and do not produce
  FASTA records.

Polyploid calling is **gene-level** by default: one locus per gene, and
`ploidy.tsv` / other artifacts use the gene name as the `region` column and
record-name prefix. The legacy behavior calls per **reference region** —
adjacent genes whose flanked intervals overlap are merged into one region (in
this batch, 28,133 genes became 6,465 regions, 1–58 genes each, median 2) —
available via `--ploidy-regions` (opt-in; see [docs/en/ploidy.md](docs/en/ploidy.md),
"Legacy region-level view"). `--ploidy-genes` is now the default and kept as a
pure no-op.

In one real run (default automatic dup grouping, gene-level calling and
reference homolog-pool accounting on): 24,926 genes complete (88.6%), 2,255
incomplete (8.0%), 952 not recovered (3.4%); among the 28,133 genes, 10,670
paired (37.9%) — so `sub1.fa` and `sub2.fa` each hold 10,670 sequences — 1,933
homozygous, 5,390 with missing copies, 3,500 without evidence, 6,640
inconsistent. Under the legacy region-level view (`--ploidy-regions`), 1,160
of 6,465 regions are paired, covering 2,911 genes; add
`--no-ploidy-ref-allele` to turn homolog-pool accounting off. For row-by-row
guidance see [docs/en/assembly.md](docs/en/assembly.md), "How to read the
results", and [docs/en/ploidy.md](docs/en/ploidy.md).

About `predict`: it is optional and not the default recommendation. With a
GPU, hand `target_pseudo.fa` directly to ANNEVO / Helixer / Tiberius; if
speed matters more than exact structure, project reference proteins onto the
pseudo-genome with miniprot / exonerate; if there is no GPU but reasonably
accurate gene structures are needed, use `reseq2gene predict`. See
[docs/en/predict.md](docs/en/predict.md).

## Documentation map

Each feature has its own page; the Chinese originals are in [docs/](docs/),
paired one-to-one with the English mirror.

| Module | Purpose | Default state | Doc |
|---|---|---|---|
| Installation | conda pins every dependency version; output is a single executable | — | [docs/en/install.md](docs/en/install.md) |
| assembly pipeline | assemble contigs from reads, then place them on reference gene regions; output gene-region sequences and pseudo-genome | main line; three channels + indel-aware piecewise projection on by default | [docs/en/assembly.md](docs/en/assembly.md) |
| Duplicate grouping (dupscan) | group tandem/proximal duplicate genes within the annotation so copies do not interfere during placement | on by default (internal); `--dup-backend jcvi` switches backend, `--no-dup-groups` turns it off | [docs/en/dup.md](docs/en/dup.md) |
| Pangenome mode | use multiple reference canvases jointly (panorth / panloci / `--species`), with optional canvas pruning and pan graph-resolution assist (`--pan-graph-assist`: deferred adjudication of cleanup losers + expected-copy dosage gate); non-polyploid runs output merged pan representatives `pan_pseudo.fa` | optional | [docs/en/pan.md](docs/en/pan.md) |
| F1 sub-genome phasing | `--phase` assigns each contig exclusively to one candidate parental canvas and outputs per-lineage sequence sets; mutually exclusive with `--ploidy` | optional | [docs/en/phase.md](docs/en/phase.md) |
| Polyploid locus recall | `--ploidy` recalls multiple allele copies at a locus according to the declared ploidy and reports dosages; gene-level by default (one locus per gene, `--ploidy-regions` restores the legacy region-level view) plus reference homolog-pool accounting (disable with `--no-ploidy-ref-allele`), outputs the most divergent pair per locus (sub1/sub2), with `--ploidy-all` for full allele sequences; multi-canvas opt-in `--ploidy-pan` adds cross-canvas joint recall | optional | [docs/en/ploidy.md](docs/en/ploidy.md) |
| Spliced acceptance | miniprot spliced-alignment channel; the main rescue route under within-genus divergence and for multi-exon genes | on by default (`--no-spliced` turns it off) | [docs/en/spliced.md](docs/en/spliced.md) |
| predict | sample-specific Augustus self-training and prediction, with gffcompare evaluation | optional step 2, not the default advice | [docs/en/predict.md](docs/en/predict.md) |
| Read-backed polishing (fallback) | `--polish-reads`: realign reads + consensus fix residual SNPs/small indels, extra `target_predict.fa` output | Optional/fallback, off by default | [docs/en/assembly.md](docs/en/assembly.md) |
| Benchmarks & performance | dup, pangenome and within-genus acceptance A/B measurements; wall time and memory | — | [docs/en/bench.md](docs/en/bench.md) |
| Methods & trade-offs | literature basis, criteria sources, deferred channels and restart conditions | — | [docs/references.md](docs/references.md) (Chinese) |
| Development | tests and lints | — | [docs/en/dev.md](docs/en/dev.md) |

## Known limitations

- **Relies on the related-species reference and annotation**: a missing
  reference, annotation errors, or excessive sample–reference divergence all
  bias recruitment and the training set.
- Only coding regions the reference can guide to are covered; regions outside
  the reference are not in the output.
- Positions in the pseudo-genome without read coverage remain N, so the
  affected genes may be partial.
- Only CDS is trained/predicted; UTRs are not predicted. Without RNA-seq,
  splice sites are determined by the training set and the sequence itself.
- Low-complexity and tandem-repeat regions lack region-unique k-mers and may
  fail to anchor or be conservatively skipped; the default automatic dup
  grouping mitigates tandem/proximal copies detectable from the annotation
  (the internal backend stays within the proximity window; more divergent or
  out-of-window families can switch to the collinearity backend with
  `--dup-backend jcvi`). Within a duplicate gene group, the consensus of the
  best-covered member is copied to less covered members (N positions only);
  real differences between copies cannot be resolved from short reads and are
  flagged `dup_share=shared` in the manifest. `dup_dosage` is a
  placement-coverage/λ hint without GC or composition correction; it is not a
  CNV call.
- Large-scale rearrangements or inversions between sample and reference are
  not modeled: contigs are only placed at the corresponding reference
  position.

## Repository layout

```text
README.md / README.en.md   bilingual hubs: positioning, install, navigation, known limitations
docs/en/                   English feature docs; docs/ holds the Chinese originals
docs/references.md         method literature and design trade-offs (Chinese)
docs/*.svg                 diagrams (architecture / pangenome / phase / ploidy / spliced)
crates/reseq-common   FASTA/FASTQ, gzip sniffing, timing/memory stats
crates/reseq-kmer     k-mer encoding, canonical form, minimizers, counters, histograms
crates/reseq-graph    contig building, cleaning, scaffolding, reference-guided
                      gene-region extraction, protein recruitment (protein),
                      allele handling, duplicate scanning (dupscan), output
crates/reseq-cli      reseq2gene CLI: assembly pipeline + dupscan + predict orchestration
scripts/              read simulation, contig/scaffold/target evaluation
scripts/predict_genes.py   Augustus conservative training-set selection, training, full prediction
scripts/eval_prediction.py gffcompare evaluation of predicted GFF vs reference annotation
environment.yml            full environment (Rust 1.96 + Python + miniprot + Augustus + gffread + gffcompare)
environment.predict.yml    lean prediction environment (no Rust)
environment-polish.yml     optional read-backed polishing environment (minibwa/minimap2/samtools)
scripts/install.sh         conda env create + cargo build --locked + install into the env's bin/
work/                      benchmark data and outputs (not tracked)
```

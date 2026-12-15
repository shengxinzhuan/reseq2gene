# reseq2gene — related-species-guided coding-region recruitment and gene prediction

> 🌐 The canonical README is the Chinese [`README.md`](README.md) (updated
> first); this file is its English translation.
> 本文件是中文版 `README.md` 的英文译文，中文版为优先版本。

`reseq2gene` works on resequencing DNA data. Given a **closely related
species' genome FASTA + GFF/GTF annotation**, it first assembles the sample's
Illumina reads **globally de novo** into contigs (the reference is entirely
uninvolved during assembly), then locates and projects those sequences back
onto the annotated gene windows **in reference coordinates** through **three
placement channels**: reference-unique DNA k-mers, protein anchors, and the
**default-on miniprot spliced acceptance** — the third being the workhorse
under high within-genus divergence (`--no-spliced` opts out). The result is a
sample pseudo-genome (`target_pseudo.fa`). Gene-structure prediction is
deliberately decoupled and optional.

This is not a whole-genome de novo assembler: the reference genome and
annotation are required inputs, output coordinates match the reference, and
only coding regions the reference can guide to are covered.

![reseq2gene architecture](docs/architecture.svg)
*Architecture diagram (labels in Chinese).*

## Advantages, and how we differ from Easy353

The usual point of comparison is **Easy353** (Zhang et al., *Mol Biol Evol*
2022, doi:[10.1093/molbev/msac261](https://doi.org/10.1093/molbev/msac261),
[github.com/plant720/Easy353](https://github.com/plant720/Easy353)): it also
recruits sequences from resequencing reads using a related species' reference,
but it runs on a different track — it recovers only the 353 low-copy nuclear
Angiosperms353 markers for phylogenomics, while we target the full annotated
coding space, keep coordinates aligned to the reference, and can additionally
deliver sample-specific gene structures. Key advantages:

- **Global de novo first — the reference locates, it never shapes**: contigs
  are connected by read evidence alone; the reference neither participates in
  assembly nor can it forge a connection that the reads do not support.
  `target_placements.tsv` / `target_alleles.tsv` record each contig's anchors,
  orientation and vote counts, so which paths genuinely exist in the graph and
  which merely look contiguous because the reference suggests them is obvious
  at a glance — no need to rationalize the assembly after the fact;
- **Full annotation scope**: recruitment follows the user's GFF/GTF gene by
  gene (observed: 27,381 genes, 482 pseudo-chromosome records / 356 MB); no
  fixed marker panel;
- **Protein anchors ≈ domain-level recognition, keeping phylogenetic bias
  low**: the second channel indexes amino-acid k-mers translated from the
  reference CDS (default k=5 aa; a contig needs ≥2 anchors to be accepted).
  Synonymous substitutions leave the peptide unchanged, so loci already "fully
  silent" at the DNA level can still hook in at the peptide level — behaving
  like recognizing conserved domains rather than aligning whole sequences.
  Recruitment success is far less sensitive to the sample–reference kinship
  distance than DNA k-mers alone, pushing the "all near hits, no far hits"
  systematic bias as low as possible;
- **Spliced acceptance (third channel, the default workhorse)**: the assembly
  main path drives a miniprot subprocess **by default**, taking contigs that
  neither of the first two channels could place and accepting them as
  gap-free splice blocks into the same column-vote pool — the high-divergence
  workhorse (within-genus point divergence ~10–25%). On the hardest measured
  sample: missing 3,040 → 3,001, 2,638 splice blocks placed, wall/memory delta
  within noise (12 m 56 s → 12 m 39 s, +4 MB; see the [Within-genus acceptance A/B](docs/en/bench.md)
  section for the honest-demotion reading). `--no-spliced`
  opts out, and opted-out artifacts are byte-identical to the pre-default
  path (dual-track baselines pinned). It is a *rescue* channel, not a recall
  oracle: without a contig at a locus, no protein-level engine can conjure
  one from nothing;
- **Coordinates = reference coordinates**: the pseudo-genome inherits the
  reference chromosome frame, so predictions can be compared against, traced
  to, and merged with the reference annotation directly;
- **Prediction is decoupled**: the same `target_pseudo.fa` can go to the
  built-in CPU Augustus self-training, or ANNEVO / Helixer / Tiberius (GPU),
  or miniprot / exonerate (protein projection);
- **Diploid-aware**: allele grouping and redundant-clone purging, with
  `--alt-pseudo` writing a second set of allele-specific pseudo-chromosomes;
- **Engineered**: single Rust binary, all-core parallelism, every dependency
  version pinned by conda.

Differences across the shared steps (related-reference guidance → read
recruitment → target sequences):

| Dimension | Easy353 | reseq2gene |
|---|---|---|
| Goal | 353 nuclear markers (phylogenomics) | full annotated coding space + optional gene structures |
| Reference form | gene-level orthologous CDS (scraped from Kew ToL or user-supplied); no genome/annotation | reference genome FASTA + GFF/GTF (required) |
| Recruitment | exact 31-mer hash filtering of reads → per-locus greedy assembly (41-mer, weighted by reference position; not a standard weighted dBG) | global cDBG assembly → three-channel (reference-unique DNA k-mers + protein anchors + miniprot spliced acceptance, default-on) placement and projection |
| Divergence tolerance | relies on exact k-mer matches; sensitivity drops first as divergence grows | peptide-level "domain-style" recognition plus profile-based splice acceptance (miniprot, default-on); still lands under ~10–25% within-genus point divergence |
| Output | per-gene sequences | reference-coordinate pseudo-genome + manifest (+ optional GFF3/GTF) |
| Diploid/alleles | none (single consensus) | allele grouping / purging / second allele pseudo-genome |
| Implementation | multithreaded Python (authors report <30 min, <10 GB per sample) | single Rust binary; counting, bucketing, assembly and placement all parallel |

If all you want is "353 markers for phylogenomics", Easy353 is lighter and
more focused; "sample-specific gene structure in reference coordinates" is
the problem this tool solves.

The software is **one main step, with two optional extensions around it**:

1. **Step 1: assembly** — build contigs from reads, place them on reference
   gene regions via three channels — reference-unique DNA k-mers / protein
   anchors / **default-on miniprot spliced acceptance** — and output
   gene-region sequences and pseudo-chromosomes; its optional pre-processing
   **dupscan** (tandem / proximal duplicate grouping, see [dupscan docs](docs/en/dup.md)) and the optional parallel **panorth /
   panloci** (pangenome multi-reference mode, see [pangenome docs](docs/en/pan.md)) both plug into `assembly` through flags;
2. **Step 2: predict (optional, not the default recommendation)** — train a
   sample-specific Augustus model on conservative loci that are complete in
   the sample, then predict across the whole pseudo-genome, producing
   `predictions.gff3` / `.gtf`. This is the route for **no-GPU setups that
   still need reasonably accurate gene structures**; with a GPU, feed
   `target_pseudo.fa` to ANNEVO / Helixer / Tiberius directly, and if you
   only need speed and not exact structures, project reference proteins with
   miniprot / exonerate. If the dominant worry is **missing genes** (within
   a genus at high divergence, multi-exon), spliced acceptance already runs
   by default at the assembly stage — splice blocks enter the column vote
   directly.

```bash
reseq2gene assembly <reads_1.fq.gz> [reads_2.fq.gz] \
    --ref near_species.fa --gff near_species.gff3 -o out
reseq2gene dupscan  --ref near_species.fa --gff near_species.gff3 -o groups.tsv  # optional
reseq2gene assembly ... --dup-groups groups.tsv -o out                            # build gang domains
reseq2gene predict out --ref-gff near_species.gff3   # optional
```

## Installation

A conda environment provides every dependency, versions pinned in
`environment.yml`:

```bash
./scripts/install.sh
conda activate reseq2gene
reseq2gene --help
```

Full dependency list and versions, the conda-free cargo build, and where the
binary lands: see [docs/en/install.md](docs/en/install.md).

## Documentation

Too many features for one page — each has its own page. 中文原文在
[docs/](docs/)，与英文逐节对应。

| Module | One-liner | On by default? | Doc |
|---|---|---|---|
| Installation | conda pins every dependency; single binary | — | [docs/en/install.md](docs/en/install.md) |
| assembly pipeline | reads → global cDBG assembly → three-channel placement; gene regions + pseudo-genome | the main line, all three channels on | [docs/en/assembly.md](docs/en/assembly.md) |
| dupscan / `--dup-groups` | tandem / proximal duplicate groups feeding gang domains | opt-in pre-step | [docs/en/dup.md](docs/en/dup.md) |
| Pangenome mode | multiple reference canvases (panorth / panloci / `--species`), optional canvas pruning | opt-in | [docs/en/pan.md](docs/en/pan.md) |
| F1 sub-genome phasing | `--phase` mutually-exclusive assignment; exclusive with `--ploidy` | opt-in | [docs/en/phase.md](docs/en/phase.md) |
| Polyploid locus recall | `--ploidy` per-locus dosage under the four laws | opt-in | [docs/en/ploidy.md](docs/en/ploidy.md) |
| Spliced acceptance | miniprot third channel, the workhorse at genus-level divergence | on (`--no-spliced` to opt out) | [docs/en/spliced.md](docs/en/spliced.md) |
| predict | sample-specific Augustus self-training + gffcompare eval | optional step 2, not the default advice | [docs/en/predict.md](docs/en/predict.md) |
| Benchmarks & performance | dup / pangenome / genus A/B, wall clock and memory, measured | — | [docs/en/bench.md](docs/en/bench.md) |
| Methods & trade-offs | literature, criteria, deferred channels | — | [docs/references.md](docs/references.md) (Chinese) |
| Development | tests and lints | — | [docs/en/dev.md](docs/en/dev.md) |

## Known limitations

- **Depends on the related-species reference and its annotation**: if the
  reference is missing, misannotated, or too diverged from the sample, both
  recruitment and the training set become biased.
- Only coding regions the reference can guide to are covered; regions absent
  from the reference are not in the output.
- Positions in the pseudo-genome without read coverage remain N, so the
  affected genes may be partial.
- Only CDS is trained/predicted, no UTRs; with no RNA-seq, splice sites are
  decided by the training set and the sequence itself.
- Low-complexity/tandem-repeat regions lack region-unique k-mers and may fail
  to anchor or be conservatively skipped; `dupscan` + `--dup-groups` mitigate
  annotation-detectable tandem/proximal copies (the internal backend stays
  within the proximity window; `--backend jcvi` adds collinearity-based
  grouping for more divergent or far-window families). Pile-back shares the gang consensus — real differences
  between copies (a copy already on its own neofunctionalized track) cannot be
  phased out of short reads and are flagged `dup_share=shared` in the manifest.
  `dup_dosage` is an uncorrected placement-depth/λ hint, not a CNV call.
- Large-scale rearrangements/inversions between sample and reference are not
  modeled: contigs are only ever placed at the corresponding reference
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
scripts/install.sh         conda env create + cargo build --locked + install into the env's bin/
work/                      benchmark data and outputs (not tracked)
```

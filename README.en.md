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
  within noise (12 m 56 s → 12 m 39 s, +4 MB; see the "Within-genus
  acceptance A/B" section for the honest-demotion reading). `--no-spliced`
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
   **dupscan** (tandem / proximal duplicate grouping, see the "Tandem /
   proximal duplicates" section) and the optional parallel **panorth /
   panloci** (pangenome multi-reference mode, see the "Pangenome mode"
   section) both plug into `assembly` through flags;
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

We recommend letting the conda environment provide every dependency
(including the Rust toolchain), with versions pinned by
`environment.yml`:

```bash
./scripts/install.sh
# equivalent to:
#   conda env create -f environment.yml
#   conda activate reseq2gene
#   cargo build --release --locked
#   install -m 0755 target/release/reseq2gene "$CONDA_PREFIX/bin/"
```

Commands below use the environment's `reseq2gene`; if you only built locally
without installing, substitute `./target/release/reseq2gene`.

`environment.yml` pins `rust=1.96.0`, `python=3.11`, `miniprot=0.18` (the
engine behind assembly's default spliced-acceptance channel), `augustus=3.5.0`,
`gffread=0.12.9`, `gffcompare=0.12.10`; `Cargo.lock` pins crate versions.
After the build, `reseq2gene` lives in the environment's `bin/`:

```bash
conda activate reseq2gene
reseq2gene --help
```

If you already have a usable Rust toolchain, you can build without conda:

```bash
cargo build --release --locked
# binary: target/release/reseq2gene
```

## Step 1: assembly

```bash
# paired-end resequencing reads (.gz auto-decompressed)
reseq2gene assembly \
    reads_R1.fq.gz reads_R2.fq.gz \
    --ref near_species.fa --gff near_species.gff3 \
    --flank 5000 --k 25 --cpu 32 \
    -o out

# single-end reads
reseq2gene assembly \
    reads.fq.gz \
    --ref near_species.fa --gff near_species.gff3 \
    -o out
```

Input conventions:

- 1 positional argument = single-end reads; 2 = paired R1/R2;
- `--ref` and `--gff` must be given together;
- if `-o` is a prefix, outputs are `out.*`; if it is a directory (or ends
  with `/`), outputs use fixed names `reseq.*` inside it.

Main outputs:

```text
out.target_regions.fa           sample sequence per gene region (gene body ±flank)
out.target_genes.fa             sample sequence per gene body (keyed by reference gene)
out.target_placements.tsv       contig → region placement/orientation/anchors/source
out.target_summary.json         region counts, coverage, dna/protein source stats
out.target_pseudo.fa            pseudo-chromosomes: sample bases in reference coords, rest N, 1000-N pads
out.target_pseudo.gff3          reference gene coordinates on the pseudo-chromosomes, with status
out.target_gene_manifest.tsv    one row per gene: status/covered/identity/source
out.target_purged.fa            purged allele/redundant contigs (alt per locus)
out.target_alleles.tsv          allele-group detail (primary/alt, concordance, overlap)
out.target_het.tsv              site differences between primary and alt
out.target_pseudo_alt.*         optional (--alt-pseudo): second pseudo-genome from alt alleles
out.contigs.fa                  contigs used for recruitment
out.scaffolds.fa                scaffolds (when PE input given)
out.assembly_stats.json         contig/scaffold statistics
```

Common options:

| Option | Description |
|---|---|
| `--ref FASTA`, `--gff FILE` | related-species reference genome and annotation (required) |
| `--flank INT` | bases retained on each side of the gene body, default 5000 |
| `--k INT` | k-mer for contig construction, default 25 |
| `--cpu INT` | threads, default all available cores |
| `--target-seed-k INT` | reference anchoring k-mer, default 21 |
| `--target-min-anchors INT` | minimum unique anchors to accept a contig, default 2 |
| `--target-min-majority F` | projection majority threshold; below it → N, default 0.6 |
| `--max-recall` | recall-first: majority threshold relaxed to 0.34, output bases wherever covered |
| `--protein-k INT` | amino-acid k-mer for protein recruitment, default 5; 0 disables |
| `--fill-gaps` | fill N positions inside regions with read consensus (off by default) |
| `--local-assemble` | local assembly per region to fill remaining long gaps (off by default) |
| `--pseudo-mode chrom\|region` | pseudo-chromosome layout (default chrom; coordinates = reference + pad) |
| `--pseudo-pad INT` | leading/trailing N length on pseudo-chromosomes, default 1000 |
| `--alt-pseudo` | additionally write the second (alt-allele) pseudo-genome |
| `--allele-pair-budget INT` | purge fuse (opt-in, default 0 = unlimited/legacy, byte-identical): a region exceeding the pair budget abandons allele purge and keeps every placement (never delete on timeout); 10000000 recommended for million-copy tandem canvases |
| `--dup-groups TSV` | tandem/proximal duplicate grouping (from `dupscan`): merge same-gang genes into one consensus domain, then pile back |

`--contigs FASTA` skips contig rebuilding and re-runs gene-region extraction
on an existing `out.contigs.fa`; `--links TSV` restores PE linkage
information.

## Tandem / proximal duplicates: dupscan + --dup-groups

Near-identical copies that sit close together in the annotation (a tandem
triplet, a single copy right next to its parent) break the per-locus voting
canvas: both copies recruit almost the same anchors, so a site receives two
"both-correct" versions of the base, majority fails and fills N, spurious het
sites explode, and allele purging mistakes real paralogs for redundancy and
purges them. The fix is **merge first, recruit together, pile back after**:

```bash
reseq2gene dupscan --ref ref.fa --gff ref.gff3 -o groups.tsv
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz --ref ref.fa --gff ref.gff3 \
    --dup-groups groups.tsv -o out
```

- **dupscan** (internal, deterministic, no external deps): cluster GFF CDS by
  parent into genes → canonical DNA k-mer (default 17, tolerates 2–3%
  divergence) bottom-32 MinHash signatures → pairwise Jaccard only within a
  "same chromosome + nearby window (10 genes / 500 kb)" → connected components
  become gangs, gaps ≤ 50 kb labeled tandem else proximal; members resolve
  back to gene names via the annotation hierarchy. Whole-genome distent
  collineity is out of scope for the internal backend (an external one, e.g.
  jcvi, can produce the same contract file).
- **consumption**: a gang's gene regions are merged into one convex-hull
  canvas in reference coordinates (to keep the global-unique k-mer count
  honest, neighbour regions overlapping the hull are absorbed too — they still
  output normally but are not members); projection, gap-filling and local
  assembly all run at the domain level, each member is sliced back as usual,
  and the coordinate frame is unchanged. When everything finishes, one **pile-
  back** pass copies the best-covered member's gene-body consensus, 5'-anchored
  and shift-aligned, filling only N into under-covered siblings — no re-alignment,
  so indel-induced misalignment stays N. The manifest records each gene's
  source with `dup_group` / `dup_share` (direct / shared / none).
- **gang-level phasing**: within a merged domain, a purge pair whose placements
  each belong to a **different member copy** (a placement must cover ≥50% of
  that member's body with dominance margin ≥2× over the runner-up slice) is no
  longer purged against each other — this is the root of the fake heterozygosity
  in collapsed tandem regions. The manifest gains `dup_hap` (contig id of the
  primary placement carrying the member; same id = same consensus source) and
  `dup_dosage` (mean retained-placement k-mer coverage over the member body
  divided by the sample λ: ≈1 for one diploid copy, ≈n for n collapsed copies,
  ≈0 when the sample lacks that copy; `-` when λ is unknown).

Measured (real reference under the anonymized codename Ref-A: 386 Mb / 27,381 genes, same PE150 data, `--cpu 64`,
all features): dupscan takes **1.5 s / 524 MB**, finding **368 gangs (317
tandem / 51 proximal) across 795 genes (3.0%)**. With `--dup-groups` the full
run takes **15 min 28 s / 43.2 GB** (guard run of the default path: 16 min 07
s, all 12 frozen md5s **identical ✓**): regions 7,060 → 6,811 (67 neighbour
regions absorbed), placements **+17,512** (near-identical copy regions stop
losing anchors to cross-copy ambiguity), total covered **+2.51 Mb**; member
genes: `full` 467 → **586**, `missing` 28 → **15**, total covered
**+84,815 bp (+5.3%)**, and the pile-back borrowed **140,216 bp of consensus
for 359 members** (`dup_share=shared`). Among 26,586 bystander rows, 778
(2.9%) shifted by ~1 bp to a few hundred bp — normal redistribution from
absorbed shared canvases and best-cluster contig re-assignment across domains.
D3 measurements: **dup_dosage filled for 795/795 members** (median **0.88**,
p95 **2.34**; **51 members at ≈0** — copies the sample lacks, exactly the case
the hint column exists to expose); `dup_hap` on 17/795 (remaining members'
placements never reach the "single placement covering ≥50% of the body"
dominance bar — abstain rather than guess). The same-gang purge exemption fired
**0 times on Ref-A**, reported as measured: the allele comparison gate (overlap
≥0.8× the shorter placement) almost only admits same-slot placement pairs,
while Ref-A tandem copies mostly assemble into cross-copy collapsed (seam-riding,
dominance-ambiguous by design) placements — so the gang run's purged +117 /
het +400 over baseline remain inside the same-slot-ambiguity scope whose fix
is copy-private-k-mer origin attribution (D3b candidate). The exemption's
semantics are pinned by unit tests and the synthetic e2e, and the predicate
does bite where inter-copy spacing is small relative to contig length.

### Optional jcvi backend (`--backend jcvi`)

The internal backend only compares inside "same chromosome + proximity window";
more divergent or far-window paralogous expansions can use external
collinearity evidence through a separate conda env (`environment-jcvi.yml`:
jcvi + LAST):

```bash
conda env create -f environment-jcvi.yml
reseq2gene dupscan --ref ref.fa --gff ref.gff3 -o groups.tsv \
    --backend jcvi --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python
reseq2gene assembly ... --dup-groups groups.tsv -o out     # downstream unchanged
```

Division of labour: LAST does the CDS all-vs-all (same parameters jcvi's
ortholog uses, but **skipping** its P98 anchor filter — tandem copies often sit
below 98% identity and that filter zeroes the evidence); jcvi's
`catalog tandem` groups them with MCScan-style proximity criteria (annotation
rank window + hitlen/evalue gates); this project handles safe id mapping,
tandem/proximal coordinate classification and min_sim (internal MinHash
signatures), emitting the **same TSV contract** — the consumer chain needs no
changes. On the synthetic fixture both backends produce a byte-identical gang
TSV.

Full-Ref-A measurement (same data): the jcvi backend's dupscan takes just
**24.3 s**, calling **1,724 gangs (1,438 tandem / 286 proximal) across 5,346
genes (20.1%)** — the rank-window + alignment-gate criteria are markedly
broader than the internal proximity window (368 / 795). The downstream chain
consumes the TSV unchanged: all 12 frozen md5s of the default path stay
**identical ✓**; the gang run takes **17 min 31 s / 43.4 GB**, regions
7,060 → 5,495 (266 absorbed), member coverage **+529,645 bp** in total,
`full` 4,425 → 5,022, `missing` 69 → 27, and pile-back borrowed **759,834 bp
of consensus for 1,723 members** (internal: 359 / 140,216); dosage median
1.35. Notably, **the internal member set (795) is a strict subset of the jcvi
one (5,346)**, and none of the 4,551 extra genes regressed on coverage —
though false merges among them are unverifiable from the reference alone.
Positioning: **internal is the strict default, jcvi the high-recall option**;
both emit the same contract and are interchangeable.

The downstream full evaluation of the three pseudo-genomes (ANNEVO + BUSCO
across all three runs) lives in "Benchmarks · full evaluation of dup
grouping": **directional gains, no false-duplicate side effects**.

## Pangenome mode: panorth / panloci / assembly --species

![reseq2gene pangenome mode diagram](docs/pangenome.svg)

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

### Canvas pruning: --pan-prune (opt-in)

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

### F1 sub-genome phasing: --phase

![reseq2gene F1 phasing diagram](docs/phase.svg)

For F1 lineages (allotetraploid-like, but only two genomic copies), the pan
consensus view is the wrong frame: it lets the two parental alleles borrow
evidence from each other. `--phase` inverts the view — **every contig gets
exactly one owner**, and each canvas yields a clean slice:

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species c1=g1.fa:g1.gff3 --species c2=g2.fa:g2.gff3 \
    --species c3=g3.fa:g3.gff3 --species c4=g4.fa:g4.gff3 --pan-loci loci.tsv \
    --phase --phase-lineages S1=c1,c2 --phase-lineages S2=c3,c4 -o out
```

- **Evidence**: for each contig, `anchors` totals over all placements
  (dna/protein/pe) are compared across canvases; sole placement, or a winner
  ≥ `--phase-margin` (default 2) × runner-up → `owner:si`; a tie →
  `ambig:tie`, short of margin → `ambig:margin` — ambiguous contigs appear in
  tables only, never in sequence; zero evidence → `unplaced`, replayed through
  every filtered extraction (a changed competition may place it after all).
  Ownership is locus-granular by construction: unitigs break at divergence
  bubbles, and shared syntenic filler does not vote;
- **Outputs**: the full `out.<sp>.phase.target_*` family (each slice stays in
  its own parental coordinates; cross-lineage borrowing is disabled, PAV sites
  remain all-N) plus `out.phase.tsv` (`#phase v1`: contig / assignment /
  ratio / per-canvas anchors+len, fully traceable) and
  `out.phase_locus.tsv` (pan-table cells + a `lineage` verdict column; a hit
  requires coverage ≥ span/10 so edge bleed from neighbouring placements cannot
  fake a locus);
- **QC**: `--phase-lineages LIN=canvas,…` states the pedigree prior (an F1 hits
  exactly one canvas per lineage per locus) and the banner reports "exactly-1
  loci N / total"; lineage members are any grouping of canvas names — define
  them from the pedigree; lineages is an optional QC annotation that never
  gates output, and a changed lineage definition can be recomputed offline
  from the covered columns of `out.phase_locus.tsv` — no re-run needed;
- N-way by design (2–8 canvases; the two-way case is just N=2); the consensus
  view (without `--phase`) is byte-identical. The synthetic four-way F1 fixture
  passes all 14 assertions: clean owners, a tandem pair split one-copy-per-P-
  slice (`S2of2`, flagged), an equidistant locus → `ambig:tie`, a 4% within-
  lineage locus at ratio 1.93 → `ambig:margin`, and a true PAV staying all-N
  while the consensus view still pile-backs via xspecies (borrowing lives only
  in the pan view).

Measurement 1 (Ref-B, four canvases × one within-lineage sample, cpu32: wall
clock **2 h 48 m**, peak RSS **32.2 GB**, ~1.6× the consensus pan run):
**purity fully delivered** — `dup_share=xspecies` drops to exactly zero in all
four phase slices, manifest full genes fall only 0.4–1.0% (within-lineage canvas: 22,344 →
22,230), and in-window placements collapse 8.7M → 0.8–1.2M, what gets expelled
being almost entirely non-discriminative filler outside gene windows; the
`lineage` column simultaneously provides a per-locus trust list as defined by
the pedigree.

Measurement 2 (an F1 population from a cross between two near species, both
parents' whole genomes fed in): **hybrid individuals** reach a contig owner
rate of **69%**, and the curve stays nearly **flat** as margin sweeps from 1.2
to 3 (69 → 59% — every assignment is strong evidence), while parental and
backcross individuals of the same batch cap at **39%** with a steeply dropping
curve (39 → 25%): the heterozygous-vs-homozygous phasing fingerprint separates
cleanly, which also yields a cheap fingerprint stratification of the whole
population (F1 vs backcross background). The number of phasable loci grows
with parental divergence (analytic form in docs/references.md); for such
low-divergence germplasm, `--phase-margin 1.2–1.5` trades for recovery. In
both settings the consensus view ships byte-identical alongside the phased
slices.

### Polyploid locus recall: --ploidy

![reseq2gene polyploid locus recall](docs/ploidy.svg)

Every ploidy decision in the default pipeline assumes a diploid. Given a
declared ploidy `P` (3–16; autotetraploids, synthetic polyploids, …),
`--ploidy` **recalls alleles per locus** under `P`: a locus may come back with
several distinguishable allele copies plus per-copy dosage readings — but it
never fabricates. k-mer evidence proves "how many copies this locus has and how
many copies each distinguishable form has"; it cannot prove what identical
copies look like separately. Four laws:

1. **Identical sequences are inseparable**: copies whose consensus agrees
   (reference allele included) collapse into one partition annotated
   `collapsed×m` — coverage proves copy number, never per-copy identity, so
   identical sequences are never duplicated to fake allele counts;
2. **Dosage gate**: an independent partition needs
   `d_i = body-column-mean depth ÷ λ̂ ≥ --ploidy-min-dosage` (default 0.6).
   λ̂ is self-calibrated (q75 of body-column depths over evidenced loci, ÷P),
   landing directly in k-mer coverage units — no known single-copy depth;
3. **No over-reporting**: locus total `> P+0.5` → `ambig`; at most `P`
   partitions and `Σ round(d) ≤ P`;
4. **Dosage self-consistency (pool-capped)**: if `|Σ round(d_i) − round(D)| ≥ 2`
   the locus is `ambig`. The shortfall attributable to reference-allele-like
   evidence is booked as a homologous pool — but at k-mer level one cannot tell
   "the pool is the intersection of existing partitions" from "the pool holds
   independent reference copies", so the pool only fills up to the accounting
   gap (capped). A cap never invents a distinguishable copy.

Six verdicts: `recalled` (≥2 partitions, sequences emitted), `collapsed`,
`single` (one form ×P), `lowdepth` (missing copies honestly demoted),
`absence`, `ambig`. `out.ploidy.tsv` (`#ploidy v1`, 13 columns: per-partition
`A1:d1.96;A2:d1.96`, locus dosage, verdict, het-site count, direct/purged
evidence counts, homologous-pool dosage) lists every locus;
`out.ploidy_alleles.fa` contains only `recalled`.

Usage (single reference and pangenome canvases alike — under `--species` a
canvas is just a coordinate anchor; the laws hold per canvas independently):

```bash
reseq2gene assembly reads.fq.gz --ref ref.fa --gff ref.gff --ploidy 4 -o out
reseq2gene assembly reads.fq.gz --species c1=r1.fa:g1.gff --species c2=r2.fa:g2.gff \
    --pan-loci loci.tsv --ploidy 4 -o out   # per-canvas out.<sp>.ploidy.tsv + one canvas-prefixed fasta
```

- Mutually exclusive with `--phase` (cross-canvas ownership vs within-canvas
  ploidy recall — two orthogonal mechanisms); diploid is the default pipeline,
  so `--ploidy 2` is rejected;
- **Bypass promise**: `--ploidy` leaves `target_*` byte-identical (only
  `ploidy_*` JSON keys are appended) — verified by the ALL12 guard;
- under `--species`, fasta records are prefixed `{sp}_locusN_Ai` with each
  canvas keeping its own coordinates and seqids.

Measured (synthetic autotetraploid 6-locus fixture, 6× reads per copy, k=25,
self-calibrated λ̂ = 5.15; whole fixture run: 0.10 s wall, ≈0.10 GB peak):

| locus | topology | verdict | reading |
|---|---|---|---|
| L1 | block-divergent alleles 2:2 | `recalled` n=2 | 1.96 / 1.96 per copy, het 460 |
| L2 | four haplotypes, one copy each | `recalled` n=4 | Σ dosage 3.91 |
| L3 | four identical copies (= reference) | `collapsed` n=1 | dosage 3.92, zero fasta records (law 1) |
| L4 | divergent allele present in 2/4 copies | `lowdepth` | missing copies honest + pool 1.96 booked |
| L5 | PAV (no anchored evidence) | `absence` | n=0 |
| L6 | 2 divergent + 2 reference-allele copies | `lowdepth` | partition 1.96 + capped pool 2.96, never n=2 |

The two-canvas pan fixture (same tetraploid sample, byte-identical canvases)
passes all 12 assertions: per-canvas tables match row by row (canvases really
act as coordinate anchors only), the shared fasta holds exactly the summed
recalled copies, and the bypass promise holds byte-for-byte. The capability
boundary is measured too: the cleanup bubble-collapse ratio (2×) bounds which
minor alleles are recallable, and SNP-scattered alleles shatter into one
partition — both honestly degrade to `collapsed×D`, law 1 in action rather than
a bug.

### Spliced acceptance engine: on by default (--no-spliced to opt out)

![reseq2gene spliced acceptance](docs/spliced.svg)

Why this exists: in the Ref-A genus batch (31 samples, ~10–25% within-genus
point divergence) genes_full swings between 4% and 56% across samples, and
missing loci are 100% zero-placement; "coverage ≥ 0.9 yet identity < 0.9"
appears at most 16 times batch-wide — the loss lives at the **anchoring
layer**, not the threshold layer: exact DNA k-mers (k = 21/25) and ≥8aa
contiguous protein seeds shatter under point divergence, and multi-exon genes
cannot chain in a model of "one start per contig + gapless projection
`pl.start+i`". The channel drives **miniprot** as a subprocess by default (same idiom as
`predict` calling Python or dupscan calling jcvi): for **zero-placement**
contigs (≥ 300 bp, unplaced by DNA/protein/PE) it takes the gene-protein
library (concatenated multi-CDS translations from the GFF) through
`miniprot -t CPU -G <max_intron>`, cuts **gap-free exon blocks** along the
`cs:Z` tape wherever the alignment fully balances, and feeds them with
`qstart` into the same column vote. Intron columns honestly stay `N` (not
counted as covered), in-block indels force a split so downstream columns do
not drift with the reference projection, and true deletions stay zero-placed —
the no-overclaim semantics match the default channels exactly.

```bash
reseq2gene assembly r1.fq.gz r2.fq.gz \
    --ref ref.fa --gff ref.gff3 --dup-groups ref.dup_groups.tsv \
    --k 25 --flank 5000 --cpu 32 -o out/reseq        # no flag needed: on by default
reseq2gene assembly … --no-spliced -o out/reseq      # escape hatch: pre-default path
```

| Flag | Default | Meaning |
|---|---|---|
| `--no-spliced` | off (i.e. the channel runs) | opt out of spliced acceptance; artifacts become byte-identical to the pre-default path |
| `--spliced` | — (kept for compatibility) | the channel is already on; passing it is a pure no-op for scripts |
| `--miniprot-bin` | `miniprot` | engine path (bare name resolved via PATH) |
| `--spliced-min-contig` | 300 | shortest contig handed to the engine (bp) |
| `--spliced-min-block` | 24 | shortest accepted placement block (codons) |
| `--spliced-max-intron` | 200000 | max intron (passed through as miniprot `-G`) |

Observability: stderr banner `spliced: ...` with block / contig / query counts;
JSON keys `spliced_placements`, `spliced_contigs`, `spliced_queries`,
`spliced_no_cs` are injected only when enabled; the artifact
`<out>[.canvas].spliced.paf` lives and dies with those keys; manifest `sources`
gains a dedicated `spliced` token.

Boundaries and known behavior: now that the channel is default-on, the engine
preflight runs **first** — a missing miniprot aborts `assembly` immediately
with a `--miniprot-bin` hint, before even the input-file checks (never a
silent downgrade); `--no-spliced` output never touches the engine; combining
`--spliced` with `--no-spliced`, or passing companion flags under
`--no-spliced`, errors out as contradictory intent; annotation-free pure
de-novo runs skip the channel silently.

**Unified default across the three modes** (one placement-layer channel, no
per-mode fork): pan multi-reference runs it once per canvas against that
canvas's own protein library; under `--phase` each canvas re-extraction reruns
miniprot and overwrites that canvas's `.spliced.paf` (per-canvas results stay
independent; the e2e fixture confirms lineage assignments are unchanged by
spliced placements); under `--ploidy` the dosage four-laws layer ignores
spliced placements (`dup_dosage` skips Spliced rows to keep one dosage unit;
the purge gate only clears Dna rows) — spliced only affects the presence /
column-vote layer. A profile-HMM (BUSCO-style) channel was evaluated and
deferred — criteria and restart conditions in
[docs/references.md](docs/references.md), last section. Real-batch cost is
measured in the genus A/B benchmark section.

## Step 2: predict (optional)

This step is not required. `target_pseudo.fa` from `assembly` is standard
FASTA and can be handed to any gene predictor; `reseq2gene predict` is simply
a local route for users without a GPU.

Which route to pick (recommended order):

| Condition | Recommendation |
|---|---|
| You have a GPU | Prefer **ANNEVO / Helixer / Tiberius** directly on `target_pseudo.fa` — fast and accurate |
| Missing genes are the concern (genus-level divergence, multi-exon) | Already on by default at assembly (built-in miniprot spliced acceptance; see its section) |
| Speed matters, exact structures do not | Project reference proteins with **miniprot / exonerate** |
| No GPU, but high gene-structure accuracy is required | Use this section's Augustus train + predict flow (i.e. `reseq2gene predict`) |
| Coding-region sequences are enough, no gene structure needed | Skip `predict`; use assembly outputs directly |

The Augustus flow here targets the **no-GPU, sample-specific gene-structure**
scenario: it trains a sample-specific splice model from the sample's own
conservative genes, runs entirely on CPU, and the model self-trains from your
data with no pretrained weights; the price is per-record prediction, clearly
slower than GPU methods. miniprot / exonerate are the lightest option
(minutes to tens of minutes) but only yield projected gene boundaries, with
splice-structure accuracy below deep-learning and self-trained models. Our
spliced-acceptance channel (on by default) uses the same engine family as those projection tools
(miniprot as a subprocess), but block-level coordinates go straight into the
column vote, intron columns honestly stay `N`, and true deletions honestly
stay `missing` — recall numbers are in the genus A/B benchmark section.

### Environment

```bash
conda activate reseq2gene

# prediction runtime only (no Rust): lean environment
# conda env create -f environment.predict.yml
# conda activate reseq-predict
```

`predict` requires `augustus`, `autoAugTrain.pl`, `gffread` and
`$CONDA_PREFIX/config` (or an explicit `AUGUSTUS_CONFIG_PATH`) in the active
environment.

### Running

```bash
# assembly outputs used a prefix: out.*
reseq2gene predict out \
    --ref-gff near_species.gff3 \
    --threads 32

# assembly outputs used a directory: out/ (containing out/reseq.target_pseudo.fa)
reseq2gene predict out/ \
    --ref-gff near_species.gff3 \
    --threads 32

# reuse the existing model, re-predict only
reseq2gene predict out --ref-gff near_species.gff3 --skip-train

# prepare the training set and train only, no prediction
reseq2gene predict out --ref-gff near_species.gff3 --skip-predict
```

Default prediction directory: prefix → `out_predict/`, directory →
`out/predict/`. Override with `--outdir`, or specify inputs explicitly via
`--pseudo` / `--manifest`.

Training-set policy (all defaults adjustable):

- keep only reference loci with `status=full`, sufficient coverage and high
  concordance with the reference;
- at least 2 independent placements, sourced from DNA or protein anchors;
- evenly subsample up to `--max-genes` in genome order, dropping overlapping
  loci;
- shift reference CDS onto pseudo-coordinates and translate with `gffread`,
  keeping only genes that start with M, have no internal stop/N/frameshift,
  and are ≥50 aa long.

Training runs `autoAugTrain.pl --optrounds=0`; prediction splits the
pseudo-genome into one job per record, runs `augustus` in parallel, then
merges results, renames gene/transcript IDs and adds `##sequence-region`
headers.

Main outputs:

```text
out_predict/
├── training.gff              # CDS-only training GFF of conservative loci (pseudo coords)
├── training_genes.tsv        # selected reference genes/coords/CDS counts/concordance
├── training_proteins.fa      # training proteins translated by gffread
├── augustus_config/          # self-contained Augustus config + trained species
├── predictions.gff3          # final sample gene structures (gene/transcript/exon/CDS)
├── predictions.gtf           # GTF exported by gffread
├── predict_summary.json      # training/prediction counts
├── parts/                    # per-pseudo-record FASTA splits
└── logs/                     # autoAugTrain / augustus / gffread logs
```

`seqid`s in `predictions.gff3` match `target_pseudo.fa`, and coordinates
already include `--pseudo-pad`.

### Evaluation

```bash
# compare with the reference annotation (gffcompare; --coding-only compares CDS exons)
python3 scripts/eval_prediction.py \
    --pseudo out.target_pseudo.fa --ref-gff near_species.gff3 \
    --query out_predict/predictions.gff3 \
    --out-prefix out_predict/eval --coding-only \
    --gffcompare "$(command -v gffcompare)"

# BUSCO (protein mode)
conda activate busco
gffread -g out.target_pseudo.fa -y out_predict/proteins.faa out_predict/predictions.gff3
busco -i out_predict/proteins.faa -m proteins \
    -l /path/to/embryophyta_odb10 -c 32 --offline --force \
    --out_path out_predict --out busco
```

`eval_prediction.py` shifts the reference GFF onto pseudo coordinates, keeps
only genes whose span is <5% N as ground truth, and reports gffcompare
base/exon/intron/locus metrics plus gene-level CDS coverage.

## Benchmarks

A plant genome + related-species resequencing data (PE 150 bp, ~19×; the reference is collaborator data, referred
to throughout by the anonymized codename Ref-A):

- reference 386 Mb, 27,381 genes; pseudo-genome 356 MB, 482 records;
- 2,000 candidate conservative genes → 1,805 after ORF filtering
  (8,219 CDS, 2.24 Mb);
- training-set self-evaluation accuracy ≈ 0.606;
- whole pseudo-genome prediction (Augustus) produced `predictions.gff3` /
  `.gtf`.

External control on the same pseudo-genome (ANNEVO, 13 minutes, 20,824 genes
/ 25.96 Mb CDS), compared against the reference annotation per CDS (only the
19,552 reference genes in non-N regions):

| Level | Sn | Pr | F1 |
|---|---:|---:|---:|
| Base | 86.40 | 81.30 | 83.77 |
| Exon | 74.40 | 71.90 | 73.13 |
| Locus | 46.40 | 45.10 | 45.74 |

Gene-level CDS coverage: ≥50% for 78.6%, ≥95% for 66.7%, median 100%. BUSCO
(embryophyta_odb10, protein mode): C 86.2% [S 84.6%, D 1.6%] vs C 82.2% for
the reference annotation itself.

### Full evaluation of dup grouping: ANNEVO + BUSCO across all three runs

The point of pile-back is "restore genes that should be there" without
manufacturing false duplicates — and that claim deserves an independent
predictor's verdict. The same Ref-A data yielded three pseudo-genomes (no
grouping / internal / jcvi, all full-feature), and all three went through one
identical downstream chain: ANNEVO (Magnoliopsida model) gene prediction →
gffread protein extraction → BUSCO 6.1 (proteins mode, embryophyta_odb10,
n = 1,614):

| pseudo-genome | placed coverage | predicted proteins | Complete [S / D] | Fragmented | Missing |
|---|---|---|---|---|---|
| baseline (no grouping) | 206.0 Mb | 20,538 | 86.1% [84.4 / 1.6] | 4.1% | 9.9% (159) |
| `--dup-groups` internal | 208.6 Mb | 20,579 | 86.0% [84.3 / 1.7] | 4.3% | 9.7% (157) |
| `--dup-groups` jcvi | 225.2 Mb | 20,948 | 86.1% [84.5 / 1.6] | 4.3% | 9.6% (155) |

- **no side effects**: completeness C stays flat (the ±0.1 pp spread is a
  handful of BUSCOs sitting on the hmmsearch threshold line, varying run to
  run — which is also exactly the gap between the 86.2% anchor above and the
  86.1% baseline row, not a regression), and the duplication rate D does not
  move (1.6% ↔ 1.7%) — pile-back copies *the same gene* back by design, so
  BUSCO's single-copy expectation is not broken;
- **right direction**: Missing falls monotonically (159 → 157 → 155), in
  step with gene-level `missing` 28 → 15 / 69 → 27, total placed coverage
  +2.51 / +19.2 Mb, and predicted proteins +41 / +410 — gene bodies that
  actually land on the canvas are what let the predictor emit full-length
  models.

All three pseudo-genomes individually passed md5-freeze guards, so nothing
drifted on the input side.

### Pangenome A/B: four canvases vs single reference (Ref-B, ANNEVO + BUSCO)

The completeness side of the Ref-B four-genome chain runs the same downstream
as the section above (ANNEVO Magnoliopsida → gffread proteins → BUSCO 6.1,
embryophyta_odb10, n = 1,614); the control is the same within-lineage sample
run single-reference on its own lineage canvas with all features on:

| Pseudo-genome | Wall clock | Peak RSS | full / missing genes | Placed coverage | Proteins | Complete [S / D] | F | M |
|---|---:|---:|---|---:|---:|---|---:|---:|
| Single-reference baseline | 13 m 02 s | 33.8 GB | 22,092 / 197 | 103.6 Mb | 19,631 | 98.0% [97.1 / 0.9] | 1.3% | 0.7% (11) |
| Pan, four canvases (within-lineage canvas slice) | 1 h 48 m | 33.8 GB | 22,344 / 29 | 104.5 Mb | 19,663 | 98.1% [97.1 / 1.0] | 1.4% | 0.6% (9) |

- **borrowing is real gain**: manifest missing 197 → 29 (−85%), with 142 genes
  / 401.6 kb piled back as `dup_share=xspecies` on the within-lineage canvas slice; an
  independent predictor confirms the direction — BUSCO Missing 11 → 9, C
  +0.1 pp, S flat; D 15 → 16 is ±1-BUSCO threshold-line noise (same phenomenon
  as the Ref-A three-run evaluation), not a duplication-rate rise;
- **uneven cost, zero memory increment (attribution corrected)**: the ×8 wall
  clock nominally comes from Phase B running once per canvas (Phase A still
  runs once globally), but rotated-order per-stage timings show the bulk is
  one canvas's **data-specific purge blowup** (~98% of wall, independent of
  declaration position — see the corrected bullet in the canvas-pruning
  section) — linear extrapolation from canvas count overestimates what
  pruning or parallelism can buy; with `--allele-pair-budget` the same batch
  reruns in 41 m 22 s; peak RSS is identical to the single reference
  (33.8 GB, dominated by the read cache, independent of canvas count).

### Genus-level acceptance A/B: spliced acceptance (Ref-A genus batch, hardest sample)

One sample, one protocol (same flags as the original batch: dup-groups, k 25,
flank 5000, cpu 32), run twice. This is the batch's most missing-hit sample:
genes_full 3745/27381 with all 3040 missing loci zero-placed (re-run with the
current binary, the manifest matches the original batch column for column):

| Run | Wall | Peak RSS | full / partial / missing (all zero-placed) | spliced placements |
|---|---:|---:|---|---|
| `--no-spliced` (= the old default) | 12 m 56 s | 48.15 GB | 3745 / 20596 / 3040 | — |
| spliced acceptance (**now the default**) | 12 m 39 s | 48.15 GB | 3658 / 20722 / 3001 | 2638 blocks · 534 contigs (26232 protein queries, 0 records without cs) |

- **Rescued**: missing 3040 → 3001 (−39; flips: missing→full 2,
  missing→partial 37, partial→full 9); 1380 manifest rows gained a `spliced`
  source;
- **Cost inside the noise**: wall 12 m 56 s → 12 m 39 s, peak RSS +4 MB — the
  miniprot pass (26232 queries × 534 target contigs) did not move the needle;
- **Why the rescue is only −1.3% (measured boundary)**: the residual missing
  set here lives at the **contig layer** — 3001 loci have no placeable contig
  at all (unrecruited reads / assembly gaps / true deletions). The channel is
  an *acceptor*, not a *retainer*: it harvests assembled-but-unplaced contigs,
  and no protein-level engine can fabricate evidence at a locus with no
  contig. This is the concrete shape of the profile-HMM restart criterion in
  docs/references.md;
- **full −87 is an honest demotion, not a regression**: all 98 full→partial
  rows simultaneously gained a `spliced` source and lost covered_bp (mean
  −141 bp; one spot-checked locus — ID anonymized — went covered
  1776→1496 while identity rose 0.9758→0.9799; 17/98 already sat in dup
  groups). Once a second copy enters,
  the column vote flips disagreeing columns to `N` and the full gate
  (covered_frac ≥ 0.9) breaks. That turns a false "single consensus over the
  whole locus" into a truthful two-copy ambiguity;
- **Fixture and real batch pin different ends**: multi-exon chaining across a
  3700 bp intron-length difference is the capability verified 32/32 by the
  synthetic fixture; this hardest sample's loss spectrum is dominated by
  contig-layer gaps. Both facts are on the record; neither borrows the other's
  credibility.

**Dual-track guard at default-ization** (same dataset and flags as the
Performance section): the `--no-spliced` track matched all 12 frozen
artifacts — **ALL12** (wall 15 m 29 s / 43.34 GB; the old default path is
byte-for-byte intact); two independent default-track runs matched all 13
artifacts (12 + `spliced.paf`) **byte-identically to each other**, and the
baseline `bench/baseline_refA_spliced.md5` is now committed (first run wall
14 m 50 s / 43.52 GB — inside guard-track noise). On that sample (the
high-recall end of the genus batch) spliced ON moved full 20188→20202,
partial 5089→5110, missing 2104→2069 (−35; banner 3944 blocks · 731 contigs)
— same direction as the hardest sample, magnitude sample-dependent. The
compat arm `--spliced` on the new binary matched the previous ON-track
artifacts **5/5 byte-for-byte** (pure no-op, proven on real data).

## Performance (assembly, measured)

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
docs/references.md         method literature and design trade-offs
docs/architecture.svg      architecture diagram (embedded at the top of the README)
docs/pangenome.svg         pangenome-mode diagram
docs/phase.svg             F1 phasing diagram
work/                      benchmark data and outputs (not tracked)
```

## Development

```bash
cargo test --release
cargo clippy --release
```

# Step 1: assembly

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/assembly.md](../assembly.md)

`assembly` is the main step: it first assembles the reads globally de novo into
contigs, then uses the reference genome and annotation to place the contigs on
the reference gene regions. Placed contigs are voted column by column in
reference coordinates; the majority base is written into the sample sequence
(positions below the majority threshold become N). The output is per-gene
sequences plus the pseudo-genome.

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
- if `-o` is an output prefix, outputs are `out.*`; if it is a directory (or
  ends with `/`), outputs are written into it with fixed names `reseq.*`.

Adjacent genes whose flanked intervals overlap are merged into one reference
region; placement and coverage statistics work per region, while
`target_gene_manifest.tsv` still writes one row per gene. Polyploid calling is
gene-level by default (one locus per gene); the legacy region-level view requires
`--ploidy-regions`.

Main outputs:

| File | Content |
|---|---|
| `out.target_regions.fa` | sample sequence per gene region (gene body ± flank) |
| `out.target_genes.fa` | sample sequence per gene body (keyed by reference gene name) |
| `out.target_placements.tsv` | per-contig placement details: region, orientation, anchor count, source |
| `out.target_summary.json` | region counts, coverage, dna/protein source statistics |
| `out.target_pseudo.fa` | pseudo-chromosomes: sample bases filled in at reference coordinates, N elsewhere, 1000-N pads at both ends |
| `out.target_pseudo.gff3` | reference gene coordinates on the pseudo-chromosomes, with status |
| `out.target_predict.fa` | optional (`--polish-reads`): predictor-oriented FASTA after read realignment and consensus polishing (SNP/small-indel fixes; do not pair with `target_pseudo.gff3` coordinates) |
| `out.target_gene_manifest.tsv` | one row per gene: status, covered, identity, source |
| `out.target_purged.fa` | purged allele/redundant contigs (alt per locus) |
| `out.target_alleles.tsv` | allele-group details (primary/alt, concordance, overlap) |
| `out.target_het.tsv` | site differences between primary and alt |
| `out.target_pseudo_alt.*` | optional (`--alt-pseudo`): second pseudo-genome built from alt alleles |
| `out.contigs.fa` | contigs used for recruitment |
| `out.scaffolds.fa` | scaffolds (when paired-end input is given) |
| `out.assembly_stats.json` | contig/scaffold statistics |
| `out.scaffold_placements.tsv` | scaffold PE links and placement details |
| `out.target_novel.fa` / `out.target_novel.gff3` | rescue contigs without a reference homolog |
| `out.target_novel_alt.fa` / `out.target_novel_alt.gff3` | rescue alt alleles |
| `out.target_novel_alleles.tsv` | rescue allele-group details |
| `out.kmer_hist.tsv` | `--cov-hist`: k-mer count histogram (`count, distinct_kmers`) |

## How to read the results

After a run, start with `target_gene_manifest.tsv`: one row per reference gene,
and the `status` column tells you what you got —

- `full` (complete): at least 90% of the gene body has sample sequence;
- `partial` (incomplete): some sequence recovered, but below 90%;
- `missing` (not recovered): no sample sequence at all.

In one real run (28,133 genes, default automatic dup grouping on): 24,926
complete (88.6%), 2,255 incomplete (8.0%), 952 not recovered (3.4%). `target_summary.json` also aggregates the
three counts. The same row tells you how much was covered (`covered_bp` /
`covered_frac`), how similar it is to the reference (`identity`), how many
contigs landed there (`placements`), and whether they came from DNA, protein,
spliced acceptance or paired ends (`sources`) — every gene can be inspected
row by row.

Common options:

| Option | Description |
|---|---|
| `--ref FASTA`, `--gff FILE` | related-species reference genome and annotation (required) |
| `--flank INT` | bases kept on each side of the gene body, default 5000 |
| `--k INT` | k-mer length for contig construction, default 25 |
| `--cpu INT` | threads, default all available cores |
| `--target-seed-k INT` | reference anchoring k-mer length, default 21 |
| `--target-min-anchors INT` | minimum unique anchors needed to accept a contig, default 2 |
| `--target-min-majority F` | per-site majority voting threshold; below it → N, default 0.6 |
| `--max-recall` | recall-first: majority threshold lowered to 0.34, output a base wherever covered |
| `--protein-k INT` | amino-acid k-mer length for protein recruitment, default 5; 0 disables it |
| `--fill-gaps` | fill remaining N positions inside regions with read consensus (**on by default in single-reference assembly**; explicit `--fill-gaps` required for pan canvases; `--no-fill-gaps` disables) |
| `--fill-self-anchor` | anchor gap-fill reads on target-derived sample contig sequence, with iterative self-extension (no reference k-mers/alleles; requires `--fill-gaps`; mutually exclusive with `--phase`) |
| `--fill-ref-bait` | only with `--fill-self-anchor`: fall back to reference region k-mers to locate reads the self index misses (coordinates only, never writes reference bases) |
| `--indel-aware-paint` | project DNA placements as colinear blocks split at anchor-offset indels, avoiding tail frame-shifts and artificial duplications/deletions when stitching adjacent contigs; large gain for ANNEVO/protein delivery (**on by default**; `--no-indel-aware-paint` reverts to legacy projection) |
| `--local-assemble` | local assembly inside regions to fill remaining long gaps (**on by default in single-reference assembly**; explicit `--local-assemble` required for pan canvases; `--no-local-assemble` disables) |
| `--polish-reads` | **optional fallback (opt-in, off by default; most samples do not need it)**: realign `target_pseudo.fa` to the real reads and fix residual projection/gap-fill SNPs and small indels with `samtools consensus`, writing a separate `out.target_predict.fa`; recommended only when default-flow protein BUSCO remains low or for highly fragmented/repetitive assemblies. Requires an optional external aligner (default `minibwa`, switchable to `minimap2`) and `samtools` (with `consensus`); see `environment-polish.yml`. The canonical `target_pseudo.fa` / `target_pseudo.gff3` coordinate contract is unchanged |
| `--polish-aligner S` | short-read aligner for `--polish-reads`: `minibwa` (default, faster on large full-scale runs; builds a BWT index first) or `minimap2` (fast in-memory index, marginally higher protein BUSCO) |
| `--minimap2-bin P` | minimap2 executable for `--polish-reads` (default: PATH lookup) |
| `--minibwa-bin P` | minibwa executable for `--polish-reads --polish-aligner minibwa` (default: PATH lookup) |
| `--samtools-bin P` | samtools executable for `--polish-reads` (default: PATH lookup) |
| `--polish-min-mq INT` | minimum mapping quality for polishing consensus, default 20 |
| `--polish-min-depth INT` | minimum depth for polishing consensus, default 1 |
| `--polish-call-fract F` | majority-base fraction threshold for polishing consensus, default 0.75 |
| `--polish-threads INT` | polishing threads, default 0 = follow `--cpu` |
| `--pseudo-mode chrom\|region` | pseudo-chromosome layout (default chrom, coordinates = reference + pad) |
| `--pseudo-pad INT` | leading/trailing N length on pseudo-chromosomes, default 1000 |
| `--alt-pseudo` | additionally output a second (alt-allele) pseudo-genome |
| `--allele-pair-budget INT` | allele-purge fuse (opt-in, default 0 = unlimited, byte-identical to the legacy behavior): when a single region's allele-pair scan exceeds the budget, that region's allele calling is abandoned and every placement is kept (keep rather than delete); 10000000 is recommended for million-copy tandem-array canvases |
| `--dup-backend S` | dup-grouping backend: `internal` (default, native, seconds) or `jcvi` (external collinearity environment) |
| `--jcvi-python P` | jcvi-backend interpreter (empty = env fallback to `python3`) |
| `--no-dup-groups` | turn default automatic dup grouping off (old default path, byte-identical) |
| `--dup-groups TSV` | override the automatic scan with explicit groups (from `dupscan`): merge each group into one consensus domain, then pile back |

`--contigs FASTA` skips rebuilding contigs and re-runs gene-region extraction
on an existing `out.contigs.fa`; `--links TSV` restores paired-end (PE)
linkage information.

`--polish-reads` is an **optional fallback post-processing step, off by default**;
most samples do not need it. It is recommended for samples whose default-flow
protein BUSCO is still low, or whose assemblies are highly fragmented/repetitive
(e.g. polyploid/WGD), as a further recovery attempt. It writes only the separate
`out.target_predict.fa` and never modifies `out.target_pseudo.fa` or
`out.target_pseudo.gff3` (indels in the read consensus change sequence length, so
the reference coordinate contract no longer applies). It targets de novo
predictors such as ANNEVO. Records omitted by `samtools consensus` (for example
uncovered or all-N contigs) are restored in the original order, and the header
`length=` field is updated accordingly. Intermediate BAM/sort files live in
`out.target_pseudo.fa.polish_work/` and are removed on exit (never written to
`/tmp`). With `--polish-aligner minibwa`, the BWT index is built temporarily in
the same work directory and cleaned up with it. External dependencies are kept
out of the main environment in `environment-polish.yml`. Currently restricted to
single-reference assembly (not multi-reference pan canvases).

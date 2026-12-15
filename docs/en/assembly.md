# Step 1: assembly

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/assembly.md](../assembly.md)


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

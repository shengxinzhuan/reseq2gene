# Polyploid locus recall: --ploidy

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/ploidy.md](../ploidy.md)


![reseq2gene polyploid locus recall](../ploidy.svg)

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

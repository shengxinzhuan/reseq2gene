# F1 sub-genome phasing: --phase

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/phase.md](../phase.md)

![reseq2gene F1 phasing diagram](../phase.svg)

When the sample comes from an F1 population (allotetraploid-like, but with only
two sets of genetic information), the pan consensus view becomes an obstacle:
it lets the allele evidence of the two parental lineages borrow from each
other. `--phase` inverts the view — **every contig gets exactly one owner** —
and outputs a clean slice per canvas:

```bash
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz \
    --species c1=g1.fa:g1.gff3 --species c2=g2.fa:g2.gff3 \
    --species c3=g3.fa:g3.gff3 --species c4=g4.fa:g4.gff3 --pan-loci loci.tsv \
    --phase --phase-lineages S1=c1,c2 --phase-lineages S2=c3,c4 -o out
```

- **Evidence**: for each contig, compare the `anchors` totals over its
  placements (dna/protein/pe) across canvases; sole placement on one canvas,
  or a winner ≥ `--phase-margin` (default 2) × runner-up → `owner:si`; a tie
  → `ambig:tie`; short of the margin → `ambig:margin` — the two ambiguous
  classes appear in tables only and never emit sequence; zero evidence →
  `unplaced`, replayed through every filtered extraction (a changed
  competition may place it after all). Ownership is locus-granular: unitigs
  break at divergence bubbles, and shared syntenic filler does not vote.
- **Outputs**: the full `out.<sp>.phase.target_*` family (each slice uses its
  own parent's coordinates; cross-lineage borrowing is disabled and PAV sites
  honestly stay all-N) + `out.phase.tsv` (`#phase v1`: contig / assignment /
  ratio / per-canvas anchors+len, fully traceable) + `out.phase_locus.tsv`
  (the same cells as the pan table plus a `lineage` verdict column; the hit
  threshold is coverage ≥ span/10, preventing edge bleed from neighbouring
  placements from faking a hit).
- **QC**: `--phase-lineages lineage=canvas,…` states the pedigree prior (for
  example, an F1 hits exactly one canvas per lineage at each locus), and the
  run banner reports "exactly-1 lineages: N / total loci"; lineage members
  can be any grouping of canvas names, defined from the pedigree. `lineages`
  is an optional QC annotation that does not affect output; after changing a
  lineage definition, the covered column of `out.phase_locus.tsv` lets you
  recompute offline without re-running.
- Works for 2–8 canvases (N-way general; the two-way case is N=2); the
  consensus view (without `--phase`) stays byte-identical. A synthetic
  four-way F1 test passes all 14 assertions: clean owners, a tandem pair split
  one copy per lineage slice (`S2of2` is flagged), an equidistant locus →
  `ambig:tie`, a 4% within-lineage locus at ratio 1.93 → `ambig:margin`, and
  a true PAV staying all-N while the consensus view still pile-backs via
  xspecies (borrowing lives only in the pan view).

Measurement 1 (Ref-B, four sets × one within-lineage sample reads, cpu32: wall
clock **2 h 48 m**, peak memory **32.2 GB**, about 1.6× the consensus pan run):
**slice purity fully delivered** — `dup_share=xspecies` drops to zero in all
four phase slices, manifest full genes fall only 0.4–1.0% (within-lineage
canvas: 22,344 → 22,230), in-window placements collapse 8.7M → 0.8–1.2M, what
gets expelled being almost entirely non-discriminative filler outside gene
windows; the `lineage` column also yields a per-locus trust list under the
pedigree definition.

Measurement 2 (an F1 population from a cross between two closely related
species, both parents' whole genomes provided): **heterozygous individuals**
reach a contig owner rate of **69%**, and the curve stays nearly **flat** as
the margin sweeps from 1.2 to 3 (69 → 59% — every assignment is strong
evidence), while **parental and backcross individuals** of the same batch cap
at **39%** with a steeply falling curve (39 → 25%) — the
heterozygous-vs-homozygous phasing fingerprint separates cleanly, which also
enables fingerprint stratification of F1 vs backcross background in the
population. The number of phasable loci grows with parental divergence
(analytic form in [references.md](../references.md)); for such low-divergence
material, `--phase-margin 1.2–1.5` trades for recovery. The consensus view
stays byte-identical in both settings, and both results are delivered
together.

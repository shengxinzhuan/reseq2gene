# F1 sub-genome phasing: --phase

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/phase.md](../phase.md)


![reseq2gene F1 phasing diagram](../phase.svg)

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

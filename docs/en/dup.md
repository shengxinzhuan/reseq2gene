# Tandem / proximal duplicates: dupscan (automatic by default)

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/dup.md](../dup.md)

Near-identical copies that lie close together in the reference annotation (for
example a tandem triplet, or a duplicated gene right next to its parent) can
interfere with independent per-locus voting: both copies carry almost the same
anchor evidence, a site receives two "equally correct" bases, majority voting
fails and fills N, spurious heterozygous sites surge, and allele purging may
mistake genuine paralogs for redundant sequences and remove them. **`assembly`
groups duplicates automatically by default** (single-reference runs scan
directly; pan/phase per-canvas groups come from panloci), with the same
strategy: **merging first, recruiting jointly, and filling back at the end**:

```bash
# default: automatic grouping (internal backend), writes out.dup_groups.tsv + manifest dup columns
reseq2gene assembly reads_1.fq.gz reads_2.fq.gz --ref ref.fa --gff ref.gff3 -o out

# the one choice: switch to the external collinearity backend
reseq2gene assembly ... --dup-backend jcvi \
    --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python -o out
```

- **Backend and switches**: default `internal` (native Rust, seconds, compares
  only within "same chromosome + proximity window"); `--dup-backend jcvi`
  switches to external collinearity evidence and needs `--jcvi-python` or the
  `RESEQ2GENE_JCVI_PYTHON` / `RESEQ2GENE_PYTHON` fallback. Pan per-canvas
  groups are produced by `panloci`; choose its backend with
  `panloci --dup-backend`. `--dup-groups FILE` feeds an explicit grouping table
  (overriding the automatic scan); `--no-dup-groups` turns automatic grouping
  off and returns to the old default path (byte-identical, pinned by
  dual-track guards). With 0 groups no `out.dup_groups.tsv` is written and no
  manifest columns / JSON keys are added. The standalone
  `reseq2gene dupscan --ref ... --gff ... -o groups.tsv` remains available for
  tables and parameter tuning.
- **Algorithm (dupscan, internal backend, deterministic, no external tools)**:
  groups GFF
  CDS by gene → builds bottom-32 MinHash signatures over canonical DNA k-mers
  (default 17, tolerating 2–3% divergence) → compares Jaccard similarity only
  within a "same chromosome + proximity window (10 genes / 500 kb)" → each
  connected component becomes a duplicate gene group (gang); a gap ≤ 50 kb is
  labeled tandem, otherwise proximal; members are resolved back to gene names
  via the annotation hierarchy. Genome-wide distal collinearity is outside the
  internal backend's scope (an external backend such as jcvi can produce a
  file in the same format).
- **Joint recruitment**: the gene regions of a gang are merged on reference
  coordinates into one convex-hull domain (to keep k-mer counts globally
  unique, neighbouring gene regions overlapping the domain are absorbed too;
  they are still output normally but do not count as members). Projection,
  gap-filling and local assembly all run at the domain level, each member is
  sliced back as usual, and the coordinate system is unchanged. After
  everything finishes, one **pile-back** pass takes the best-covered member's
  gene-body consensus, 5'-anchored and shift-aligned, and copies it into
  under-covered siblings filling only N positions — no re-alignment, so
  indel-induced misalignment remains N. The manifest records each gene's
  sequence source with `dup_group` / `dup_share` (direct / shared / none).
- **Within-group phasing**: allele purging (purge) compares "two alleles of the
  same locus" only inside a merged domain. If a pair of placements belongs to
  **different member copies** (criterion: a single placement covers ≥50% of
  that member's gene body with a dominance margin ≥2× over the runner-up),
  they are no longer purged against each other — such placements are exactly
  the source of fake heterozygosity in collapsed tandem regions. The manifest
  gains `dup_hap` (the contig id of the member's primary placement; the same
  id means the same consensus source) and `dup_dosage` (mean retained
  placement k-mer coverage over the member body ÷ sample λ: ≈1 for diploid
  heterozygotes, ≈n for n collapsed copies, ≈0 when the sample lacks that
  copy; `-` when λ is unknown).

Measured (real reference under the anonymized codename Ref-A, 386 Mb / 27,381
genes, same PE150 data, `--cpu 64`, all features; the A/B below was measured
before default-on: the baseline = no grouping, reproducible today with
`--no-dup-groups`, and internal = the current default): dupscan takes **1.5 s /
524 MB** and finds **368 duplicate gene groups (tandem 317 / proximal 51)
covering 795 genes (3.0%)**. With grouping the total run is **15 min 28 s /
43.2 GB** (no-grouping baseline: 16 min 07 s, all 12 frozen md5s
**identical ✓**): regions 7,060 → 6,811 (67 neighbouring regions absorbed),
placements **+17,512** (near-identical copy regions no longer lose anchors to
cross-copy ambiguity), total coverage **+2.51 Mb**; member genes: `full` 467 →
**586**, `missing` 28 → **15**, total covered **+84,815 bp (+5.3%)**, and
pile-back borrowed **140,216 bp of consensus for 359 members**
(`dup_share=shared`). Among the 26,586 non-member rows, 778 (2.9%) changed
coverage by about 1 bp to a few hundred bp — the normal result of absorbed
shared domains and contigs being re-assigned across domains. Dosage column:
**filled for 795/795 members**, median **0.88**, p95 **2.34**; **51 members at
≈0** (copies the sample lacks — exactly the case the pile-back and hint column
are designed to expose). `dup_hap` is set on 17/795 (the other members'
placements do not reach the "single placement covering ≥50% of the body"
dominance bar — better to abstain than to guess). **The same-group exemption
fired 0 times on Ref-A**: the allele comparison gate (overlap ≥0.8× the
shorter placement) almost only triggers between same-slot placements, while
Ref-A's tandem-copy contigs mostly assemble into cross-copy collapsed
seam-riding placements (dominance-ambiguous by design, not exempted). So the
+117 purged / +400 het shift over baseline after enabling grouping remains
inside the same-slot ambiguity scope; the fix direction is copy-private k-mer
origin attribution. The exemption's semantics are pinned by unit tests and a
synthetic end-to-end test, and it takes effect in species where copy spacing
is small relative to contig length.

**Post-default guard A/B** (Ref-A guard data, `--no-spliced` track, 27,381
genes): no grouping `full` 20,188 / `partial` 5,089 / `missing` 2,104 →
default automatic grouping `full` 20,284 / `partial` 5,006 / `missing` 2,091;
manifest `dup_share`: direct 421 / shared 359 / none 15; the automatic table
has 368 groups covering 795 genes.

## jcvi backend (`--dup-backend jcvi`)

The internal backend compares only genes within "same chromosome + proximity
window"; more divergent or out-of-window paralogous expansions can use
external collinearity evidence (requires the separate environment
`environment-jcvi.yml`: jcvi + LAST):

```bash
conda env create -f environment-jcvi.yml
# switch the backend in assembly directly:
reseq2gene assembly ... --dup-backend jcvi \
    --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python -o out
# or scan separately and feed the table explicitly (overrides the automatic scan):
reseq2gene dupscan --ref ref.fa --gff ref.gff3 -o groups.tsv \
    --backend jcvi --jcvi-python $CONDA_PREFIX/envs/reseq2gene-jcvi/bin/python
reseq2gene assembly ... --dup-groups groups.tsv -o out
```

Division of labour: LAST performs the CDS all-vs-all alignment (same parameters
as jcvi ortholog, but **not** enabling its P98 anchor filter — tandem copies
often sit below 98% identity, and that filter would zero out the evidence);
jcvi `catalog tandem` groups by MCScan-style proximity criteria (annotation
rank window + hitlen/evalue gates); this project handles safe ID mapping,
tandem/proximal coordinate classification and min_sim completion (internal
MinHash signatures), emitting the **same TSV format** as the internal backend
— downstream needs no changes. On a synthetic test both backends produce a
byte-identical grouping file.

Full Ref-A measurement (same data): jcvi-backend dupscan takes **24.3 s**,
finding **1,724 duplicate gene groups (tandem 1,438 / proximal 286) covering
5,346 genes (20.1%)** — its rank-window + alignment-gate criteria are clearly
broader than the internal backend's proximity window (368 / 795). Downstream
consumes the TSV as usual: all 12 frozen md5s of the default path stay
**identical ✓**; the grouping run takes **17 min 31 s / 43.4 GB**, regions
7,060 → 5,495 (266 absorbed), total member coverage **+529,645 bp**, `full`
4,425 → 5,022, `missing` 69 → 27, pile-back borrowed **759,834 bp of consensus
for 1,723 members** (internal backend: 359 / 140,216), dosage median 1.35.
Notably, **the internal member set (795) is a strict subset of the jcvi member
set (5,346)**; the 4,551 extra genes jcvi includes show no coverage regression,
but false merges among them cannot be verified from the reference alone. The
positioning is therefore: **internal is the strict default backend, jcvi the
high-recall backend**; both emit the same format and are interchangeable for
comparison (in pan mode the backend is chosen on `panloci --dup-backend`).

The downstream full evaluation of the three pseudo-genomes (ANNEVO + BUSCO
across all three runs) is in [bench.md](bench.md), "Full evaluation of dup
grouping": **directional gains, no false-duplicate side effects**.

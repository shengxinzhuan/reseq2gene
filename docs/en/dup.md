# Tandem / proximal duplicates: dupscan + --dup-groups

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/dup.md](../dup.md)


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

## Optional jcvi backend (`--backend jcvi`)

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

# Step 2: predict (optional)

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/predict.md](../predict.md)


This step is not required. `target_pseudo.fa` from `assembly` is standard
FASTA and can be handed to any gene predictor; `reseq2gene predict` is simply
a local route for users without a GPU.

Which route to pick (recommended order):

| Condition | Recommendation |
|---|---|
| You have a GPU | Prefer **ANNEVO / Helixer / Tiberius** directly on `target_pseudo.fa` — fast and accurate |
| Missing genes are the concern (genus-level divergence, multi-exon) | Already on by default at assembly (built-in miniprot spliced acceptance; see [spliced.md](spliced.md)) |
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
stay `missing` — recall numbers are in the [genus A/B benchmark](bench.md).

## Environment

```bash
conda activate reseq2gene

# prediction runtime only (no Rust): lean environment
# conda env create -f environment.predict.yml
# conda activate reseq-predict
```

`predict` requires `augustus`, `autoAugTrain.pl`, `gffread` and
`$CONDA_PREFIX/config` (or an explicit `AUGUSTUS_CONFIG_PATH`) in the active
environment.

## Running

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

## Evaluation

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

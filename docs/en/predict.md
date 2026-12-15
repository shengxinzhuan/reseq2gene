# Step 2: predict (optional)

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/predict.md](../predict.md)

This step is not required. `target_pseudo.fa` from `assembly` is standard FASTA
and can be handed directly to any gene predictor; `reseq2gene predict` mainly
serves users without a GPU who want to complete prediction locally.

Selection advice (in recommended order):

| Condition | Recommendation |
|---|---|
| You have a GPU | Prefer **ANNEVO / Helixer / Tiberius** directly on `target_pseudo.fa` — fast and accurate |
| Missing genes are the concern (within-genus divergence, multi-exon) | Spliced acceptance is already **on by default** at the assembly stage (built-in miniprot, see [spliced.md](spliced.md)) |
| Exact gene structures are not required, only speed | Project reference proteins onto the pseudo-genome with **miniprot / exonerate** |
| No GPU, but relatively accurate gene structures are required | Use the Augustus train + predict workflow of this page (i.e. `reseq2gene predict`) |
| Only coding-region sequences are needed, not gene structures | Skip `predict` and use the assembly outputs directly |

The Augustus workflow on this page targets **no-GPU setups that need
sample-specific gene structures**: it trains a sample-specific splice model on
the sample's own conservative genes, runs entirely on CPU, and the model is
self-trained from the data with no pretrained weights; the price is
per-record prediction, markedly slower than GPU methods. miniprot / exonerate
are the lightest option, completing in minutes to tens of minutes, but they
only yield projected gene boundaries, with splice-structure accuracy below
deep-learning methods and self-trained models. This pipeline's spliced
acceptance channel (on by default) uses an engine of the same family as those
projection tools (miniprot as a subprocess); the difference is that
block-level coordinates enter the column vote directly, intron columns
honestly stay N, and true deletions honestly stay missing — for the recall
numbers see [bench.md](bench.md), "Within-genus acceptance A/B".

## Environment

```bash
conda activate reseq2gene

# prediction runtime only (no Rust), a lean environment can be used:
# conda env create -f environment.predict.yml
# conda activate reseq-predict
```

`predict` requires `augustus`, `autoAugTrain.pl`, `gffread` and
`$CONDA_PREFIX/config` (or an explicitly set `AUGUSTUS_CONFIG_PATH`) in the
active environment.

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

Model training uses `autoAugTrain.pl --optrounds=0`; prediction splits the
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

# Installation

> ← Back to [README.en.md](../../README.en.md) · 中文版：[docs/install.md](../install.md)

We recommend installing all dependencies (including the Rust toolchain) through
a conda environment, with versions pinned by `environment.yml`:

```bash
./scripts/install.sh
# equivalent to:
#   conda env create -f environment.yml
#   conda activate reseq2gene
#   cargo build --release --locked
#   install -m 0755 target/release/reseq2gene "$CONDA_PREFIX/bin/"
```

Commands below use `reseq2gene` from that environment; if you only built
locally without installing, substitute `./target/release/reseq2gene`.

`environment.yml` pins `rust=1.96.0`, `python=3.11`, `miniprot=0.18` (the
engine behind assembly's default spliced-acceptance channel), `augustus=3.5.0`,
`gffread=0.12.9` and `gffcompare=0.12.10`; `Cargo.lock` pins the crate
versions. After installation, `reseq2gene` is in the environment's `bin/`:

```bash
conda activate reseq2gene
reseq2gene --help
```

If you already have a usable Rust toolchain, you can also build without conda:

```bash
cargo build --release --locked
# binary: target/release/reseq2gene
```

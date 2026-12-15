# 安装

> ← 返回 [README](../README.md) · 英文版：[en/install.md](en/install.md)

推荐通过 conda 环境安装全部依赖（包括 Rust 工具链），版本由
`environment.yml` 固定：

```bash
./scripts/install.sh
# 等价于：
#   conda env create -f environment.yml
#   conda activate reseq2gene
#   cargo build --release --locked
#   install -m 0755 target/release/reseq2gene "$CONDA_PREFIX/bin/"
```

下文命令默认使用该环境中的 `reseq2gene`；如果只在本地构建、没有安装，把
`reseq2gene` 换成 `./target/release/reseq2gene` 即可。

`environment.yml` 固定了 `rust=1.96.0`、`python=3.11`、`miniprot=0.18`
（assembly 默认拼接收纳通道所用的引擎）、`augustus=3.5.0`、`gffread=0.12.9`
和 `gffcompare=0.12.10` 的版本；`Cargo.lock` 固定各 crate 的版本。安装完成后，
`reseq2gene` 位于该环境的 `bin/` 目录下：

```bash
conda activate reseq2gene
reseq2gene --help
```

如果已经有可用的 Rust 工具链，也可以不使用 conda，直接构建：

```bash
cargo build --release --locked
# 可执行文件：target/release/reseq2gene
```

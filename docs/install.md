# 安装

> ← 返回 [README](../README.md) · 英文版：[en/install.md](en/install.md)


推荐全部依赖（包括 Rust 工具链）都由 conda 环境提供，版本由
`environment.yml` 固定：

```bash
./scripts/install.sh
# 等价于：
#   conda env create -f environment.yml
#   conda activate reseq2gene
#   cargo build --release --locked
#   install -m 0755 target/release/reseq2gene "$CONDA_PREFIX/bin/"
```

下文命令默认使用环境里的 `reseq2gene`；如果只是本地构建、没有安装，把
`reseq2gene` 换成 `./target/release/reseq2gene` 即可。

`environment.yml` 固定 `rust=1.96.0`、`python=3.11`、`miniprot=0.18`（assembly
默认拼接收纳通道的引擎）、`augustus=3.5.0`、`gffread=0.12.9`、
`gffcompare=0.12.10`；`Cargo.lock` 固定 crate 版本。构建完成后
`reseq2gene` 就在该环境的 `bin/` 下：

```bash
conda activate reseq2gene
reseq2gene --help
```

如果已经有可用的 Rust 工具链，也可以不用 conda 构建：

```bash
cargo build --release --locked
# 可执行文件：target/release/reseq2gene
```

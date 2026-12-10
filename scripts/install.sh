#!/usr/bin/env bash
# 在 conda 环境中构建并安装 reseq2gene。
#
#   ./scripts/install.sh
#   RESEQ2GENE_ENV=my_env ./scripts/install.sh
#
# 所有依赖（含 Rust 1.96）由 environment.yml 固定，不使用系统 Rust。
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_NAME="${RESEQ2GENE_ENV:-reseq2gene}"

if ! command -v conda >/dev/null 2>&1; then
    for prefix in "$HOME/miniconda3" "$HOME/anaconda3" /opt/conda; do
        if [ -f "$prefix/etc/profile.d/conda.sh" ]; then
            # shellcheck disable=SC1091
            source "$prefix/etc/profile.d/conda.sh"
            break
        fi
    done
fi
if ! command -v conda >/dev/null 2>&1; then
    echo "error: 找不到 conda；请先安装 miniconda/anaconda" >&2
    exit 1
fi

eval "$(conda shell.bash hook)"

if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    echo "==> 更新 conda 环境: $ENV_NAME"
    conda env update -n "$ENV_NAME" -f "$ROOT/environment.yml" --prune
else
    echo "==> 创建 conda 环境: $ENV_NAME"
    conda env create -n "$ENV_NAME" -f "$ROOT/environment.yml"
fi

# shellcheck disable=SC1091
conda activate "$ENV_NAME"
echo "==> rustc: $(rustc --version)"
echo "==> cargo: $(cargo --version)"

cd "$ROOT"
cargo build --release --locked

install -d "$CONDA_PREFIX/bin"
install -m 0755 target/release/reseq2gene "$CONDA_PREFIX/bin/reseq2gene"

echo
echo "已安装: $CONDA_PREFIX/bin/reseq2gene"
echo "使用:   conda activate $ENV_NAME"
echo "        reseq2gene --help"

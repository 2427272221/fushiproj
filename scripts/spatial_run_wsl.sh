#!/usr/bin/env bash
# 仅为本进程提供 conda 的共享库目录，不更改全局环境。
set -euo pipefail
base="${FUSHIPROJ_BASE:-$HOME/micromamba/envs/fushiproj}"
export LD_LIBRARY_PATH="$base/lib:${LD_LIBRARY_PATH:-}"
env_name=fushiproj-task11
threads=2
if [[ "${1:-}" == "tangram" ]]; then
    shift
    env_name=fushiproj-tangram
    threads=4
    export PYTHONHASHSEED=11 OPENBLAS_NUM_THREADS=1
fi
export OMP_NUM_THREADS=$threads MKL_NUM_THREADS=$threads
export MPLBACKEND=Agg
exec "$HOME/.venvs/$env_name/bin/python" "$@"

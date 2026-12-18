#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
opt=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt
export PYTHONPATH="$opt/BindCraft" MPLCONFIGDIR="$PWD/mpl" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export HF_HUB_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 XLA_PYTHON_CLIENT_PREALLOCATE=false
if [[ "$*" == *--preflight* ]]; then
 export JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES=""
else
 export JAX_PLATFORMS=cuda CUDA_VISIBLE_DEVICES=0
fi
exec "$opt/bindcraft-env/bin/python" -Bu bindcraft-run.py "$@"

#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4
exec /pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python -Bu generate_alt.py "$@"

#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
calibration="$(realpath ../../../runs/TL1A/esmfold2-calibration-20261120)"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export PYTHONPATH="$calibration/biohub-esm" OMP_NUM_THREADS=4 HF_HUB_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
exec "$python" -u run.py "$@"

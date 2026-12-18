set -euo pipefail
cd -- "$(dirname -- "$0")"
project="$(realpath ../../../..)"
cal="$project/runs/TL1A/esmfold2-calibration-20261120"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export PYTHONPATH="$cal/biohub-esm" OMP_NUM_THREADS=4 HF_HUB_OFFLINE=1 CUDA_VISIBLE_DEVICES=0
export ESM_SEED=64 ESM_STATUS_FILE=status-64.json ESM_BRIDGE_PROFILE=history
"$python" -u inference/predict.py "$cal/weights-xet" >> inference-64.log 2>&1
touch SCREEN_COMPLETE

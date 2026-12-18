set -euo pipefail
cd -- "$(dirname -- "$0")"
calibration="$(realpath ../../../runs/TL1A/esmfold2-calibration-20261120)"
python="/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python"
export PYTHONPATH="$calibration/biohub-esm" OMP_NUM_THREADS=4 HF_HUB_OFFLINE=1
export ESM_SEED=59 ESM_STATUS_FILE=status-59.json ESM_BRIDGE_PROFILE=paper_schedule
for target in IL7RA TL1A; do
 "$python" -u "$target/predict.py" "$calibration/weights-xet" >> "$target/bridge.log" 2>&1
done
touch COMPLETE

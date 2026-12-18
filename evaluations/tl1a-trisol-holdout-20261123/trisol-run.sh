set -euo pipefail
cd "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-trisol-holdout-20261123"
export ESM_SEED=53 PYTHONPATH="/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120/biohub-esm" OMP_NUM_THREADS=4
nvidia-smi --query-gpu=name --format=csv,noheader | grep -F 'NVIDIA A100-SXM4-80GB'
test -r "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120/weights-xet/ccd.pkl"
"/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python" -u predict.py "/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120/weights-xet" 2>&1 | tee trisol-seed53.log
"/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python" score53.py

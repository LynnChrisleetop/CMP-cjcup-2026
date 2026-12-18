#!/bin/bash
set -u
R=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
MAIN="$R/runs/TL1A/esmfold2-rerank-20261130"
SUB="$MAIN/il7ra"
PY="$MAIN/env/bin/python"
W="$R/runs/TL1A/esmfold2-calibration-20261120/weights-xet"
echo "waiting for the TL1A re-rank to finish $(date -u +%H:%M:%SZ)" > "$SUB/chain.log"
while pgrep -f 'esmfold2-rerank-20261130/run_esmfold2.py' > /dev/null; do sleep 60; done
echo "TL1A finished, starting IL-7R-alpha $(date -u +%H:%M:%SZ)" >> "$SUB/chain.log"
cd "$SUB" || exit 1
ESM_STATUS_FILE="rerank-status.json" "$PY" -u "$SUB/predict.py" "$W" >> "$SUB/rerank.log" 2>&1
echo "IL-7R-alpha done $(date -u +%H:%M:%SZ)" >> "$SUB/chain.log"

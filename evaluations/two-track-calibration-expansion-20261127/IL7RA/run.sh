#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export HF_HUB_OFFLINE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
stage=monomer
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$*" >> worker-state.tsv; }
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv --loop-ms=1000 > gpu-trace.csv &
trace=$!
finish() {
 local rc=$?
 kill "$trace" 2>/dev/null || :
 stamp "$stage exit=$rc"
 if ! python3 summarize.py || ! python3 report.py; then stamp postflight-failed; rc=1; fi
 exit "$rc"
}
trap finish EXIT
export PYTHONPATH=../../two-track-surface-direction-20261126:../../../runs/TL1A/esmfold2-calibration-20261120/biohub-esm
if [[ "$(cat panel.json)" == '[]' ]]; then
 printf '{"track":"IL7RA","qualified":[],"reason":"No geometry-and-local-novelty candidate"}\n' > decisions.json
 exit 0
fi
stamp "$stage"
"$p" -Bu monomer.py "$PWD" IL7RA > monomer.log 2>&1
stage=blind
stamp "$stage"
"$p" -Bu binders.py > blind.log 2>&1
if "$p" -c 'import json; import sys; sys.exit(not bool(json.load(open("decisions.json"))["qualified"]))'; then
 stage=properties-and-novelty
 stamp "$stage"
 "$p" -Bu ../../two-track-surface-direction-20261126/postcheck.py "$PWD" IL7RA > properties.log 2>&1
fi

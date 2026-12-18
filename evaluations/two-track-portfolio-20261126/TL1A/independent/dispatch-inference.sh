#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$1" >> inference-queue.tsv; }
exec 9>inference-dispatch.lock
flock -n 9 || exit 75
sha256sum -c --quiet INFERENCE-INPUT-SHA256SUMS
stage_pid=$(cat dispatch.pid)
stamp waiting_for_geometry
while [[ -r /proc/$stage_pid/stat ]] && [[ $(awk '{print $3}' "/proc/$stage_pid/stat" 2>/dev/null || :) != Z ]]; do sleep 20; done
if ! grep -q $'\tscreen_exit=0$' queue-state.tsv; then
    stamp geometry_generation_failed_or_incomplete
    exit 1
fi
"$python" -Bu prepare-inference-panel.py
if ! "$python" -c 'import json,sys;sys.exit(not bool(json.load(open("inference-panel.json"))))'; then
    "$python" -Bu run-inference.py
    stamp no_geometry_nominees_exit_0
    exit 0
fi
exec 8>../../gpu.lock
until flock -n 8; do sleep 20; done
while :; do
    row=$(nvidia-smi -i 0 --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits || :)
    if [[ "$row" =~ ^([0-9]+),[[:space:]]*0$ ]] && ((BASH_REMATCH[1] <= 4096)); then break; fi
    sleep 20
done
stamp inference_started
set +e
"$python" -Bu run-inference.py > inference-dispatch.log 2>&1
code=$?
flock -u 8
stamp "inference_exit=$code"
exit "$code"

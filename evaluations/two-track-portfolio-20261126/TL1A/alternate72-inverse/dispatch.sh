#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$1" >> inference-queue.tsv; }
exec 9>inference-dispatch.lock
flock -n 9 || exit 75
sha256sum -c --quiet INFERENCE-INPUT-SHA256SUMS
orientation=../../IL7RA/orientation
stamp queued_after_il7ra_orientation
if ! "$python" -c 'import json,sys;sys.exit(not bool(json.load(open("inference-panel.json"))))'; then
    "$python" -Bu run-inference.py > inference-dispatch.log 2>&1
    stamp no_inverse_nominee_exit_0
    exit 0
fi
while [[ ! -s "$orientation/run.exit" ]]; do
    state=$(awk '{print $3}' /proc/3162774/stat 2>/dev/null || :)
    if [[ -z "$state" || "$state" == Z ]]; then stamp orientation_dispatch_ended_without_marker; break; fi
    sleep 10
done
if [[ -s "$orientation/run.exit" ]]; then stamp "orientation_exit=$(cat "$orientation/run.exit")"; fi
exec 8>../../gpu.lock
until flock -n 8; do sleep 10; done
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

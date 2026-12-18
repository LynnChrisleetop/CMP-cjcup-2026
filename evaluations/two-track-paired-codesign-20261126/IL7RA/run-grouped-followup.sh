#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
stamp() { printf '%s\t%s\n' "$(date -Iseconds)" "$*" >> queue-state.tsv; }
stamp grouped_waiting
while :; do
  gpu=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | xargs)
  active=$(nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader)
  if [[ "$gpu" == 0 ]] && [[ -z "$active" || "$active" == '692753, 506 MiB' ]]; then break; fi
  sleep 1
done
stamp "grouped_running $active"
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv --loop-ms=500 > route-2/gpu-trace.csv &
trace=$!
code=0
./run-private.sh || code=$?
kill "$trace" 2>/dev/null || :
printf '%s\n' "$code" > route-2/exit-code
stamp "grouped_pipeline_exit $code"
python3 summarize.py
exit "$code"

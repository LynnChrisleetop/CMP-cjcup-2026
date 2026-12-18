#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
idle=0
alive() {
  local pid
  [[ -f "$1" ]] || return 1
  pid=$(cat "$1")
  [[ -r /proc/$pid/stat ]] && [[ $(awk '{print $3}' "/proc/$pid/stat" 2>/dev/null || :) != Z ]]
}
stamp() { printf '%s\t%s\n' "$(date -Iseconds)" "$*" >> queue-state.tsv; }
stamp waiting_TL1A_full_matrix
while :; do
 active=$(nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader)
 util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | xargs)
 if [[ -s ../TL1A/checkpoint-decision.json ]] && ! alive ../TL1A/stage1.pid && ! alive ../TL1A/supervisor.pid && ! alive ../TL1A/stage2.pid && [[ "$util" == 0 ]] && [[ -z "$active" || "$active" == '692753, 506 MiB' ]]; then
   idle=$((idle+1)); stamp "idle_observation $idle,$active,$util"
   if [[ "$idle" == 1 ]]; then break; fi
 else
   idle=0
 fi
 sleep 1
done
stamp "smoke_running external_load_may_recur"
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv --loop-ms=500 > public-smoke/gpu-trace.csv &
gpu_trace=$!
./bindcraft-run.sh public-smoke/plan.json > public-smoke/run.log 2>&1
rc=$?
kill "$gpu_trace" 2>/dev/null || :
printf '%s\n' "$rc" > public-smoke/exit-code
if [[ "$rc" != 0 || ! -s public-smoke/completed.json ]]; then stamp "smoke_failed $rc"; exit 1; fi
stamp smoke_complete
for i in $(seq 1 240); do
 [[ -f generation-ready ]] && break
 sleep 5
done
if [[ ! -f generation-ready ]]; then stamp cpu_strategy_unavailable; exit 1; fi
if [[ -f geometry-stop ]]; then stamp geometry_stop_no_private_generation; exit 0; fi
./run-private.sh
rc=$?
stamp "private_pipeline_exit $rc"
exit "$rc"

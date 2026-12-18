#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
stamp() { printf '%s\t%s\n' "$(date -Iseconds)" "$*" >> queue-state.tsv; }
stamp waiting_TL1A_archive_terminal
while :; do
  status=$(sed -n 's/.*"stage":[[:space:]]*"\([^"]*\)".*/\1/p' ../TL1A/dispatch-status.json 2>/dev/null | head -1)
  if [[ "$status" == gpu_released_archive_complete || "$status" == complete ]]; then break; fi
  sleep 3
done
exec 8> ../gpu.lock
flock 8 || exit 75
stamp waiting_host_idle
while :; do
  active=$(nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader)
  util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | xargs)
  free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | xargs)
  if [[ "$util" == 0 ]] && [[ "$free" =~ ^[0-9]+$ ]] && (( free >= 76800 )); then break; fi
  sleep 1
done
stamp "running context=$active GPU=$util% free_MiB=$free shared_external_load_can_recur"
./run-portfolio.sh
code=$?
printf '%s\n' "$code" > run.exit
stamp "worker_exit=$code"
exit "$code"

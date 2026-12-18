#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$*" >> queue-state.tsv; }
stamp waiting_previous_partial_terminal
while :; do
 if [[ -s ../partial-backbone/retry.exit ]] || grep -Eq 'worker_exit=[0-9]+' ../partial-backbone/retry-queue-state.tsv 2>/dev/null; then break; fi
 if [[ -s ../partial-backbone/dispatch-retry.pid ]]; then
   worker=$(cat ../partial-backbone/dispatch-retry.pid)
   if [[ ! -r "/proc/$worker/stat" ]] || [[ "$(awk '{print $3}' "/proc/$worker/stat" 2>/dev/null || :)" == Z ]]; then
     stamp previous_partial_dispatch_inactive_no_exit_record
     break
   fi
 fi
 sleep 3
done
exec 8> ../../gpu.lock
flock 8 || exit 75
while :; do
 active=$(nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader)
 util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | xargs)
 free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | xargs)
 if [[ "$util" == 0 ]] && [[ "$free" =~ ^[0-9]+$ ]] && (( free >= 76800 )); then break; fi
 sleep 1
done
stamp "running context=$active GPU=$util% free_MiB=$free shared_external_load_can_recur"
./run.sh
code=$?
printf '%s\n' "$code" > run.exit
stamp "worker_exit=$code"
exit "$code"

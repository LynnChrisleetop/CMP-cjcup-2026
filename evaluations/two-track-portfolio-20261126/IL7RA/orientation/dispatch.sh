#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
stamp() { printf '%s\t%s\n' "$(date -Iseconds)" "$*" >> queue-state.tsv; }
wait_path=../../TL1A/alternate72-recovery
stamp waiting_TL1A_alternate72
while :; do
 if grep -Eq 'inference_exit=[0-9]+' "$wait_path/inference-queue.tsv" 2>/dev/null; then break; fi
 if [[ -s "$wait_path/inference-dispatch.pid" ]]; then
   worker=$(cat "$wait_path/inference-dispatch.pid")
   if [[ ! -r "/proc/$worker/stat" ]] || [[ "$(awk '{print $3}' "/proc/$worker/stat" 2>/dev/null || :)" == Z ]]; then
     stamp alternate72_dispatch_inactive_no_exit_record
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
./run-portfolio.sh
code=$?
printf '%s\n' "$code" > run.exit
stamp "worker_exit=$code"
exit "$code"

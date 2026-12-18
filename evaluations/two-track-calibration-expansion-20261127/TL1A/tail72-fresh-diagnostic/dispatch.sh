#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$1" >> queue-state.tsv; }
finish() {
  code=$?
  flock -u 8 2>/dev/null || :
  printf '%d\n' "$code" > run.exit.pending
  mv run.exit.pending run.exit
  stamp "worker_exit=$code"
}
exec 9>dispatch.lock
flock -n 9 || exit 75
exec 8>../../gpu.lock
trap finish EXIT
sha256sum -c --quiet INPUT-SHA256SUMS
stamp queued_after_il7ra
while [[ ! -s ../../IL7RA/run.exit ]]; do
    if [[ -s ../../IL7RA/dispatch.pid ]]; then
        il_pid=$(cat ../../IL7RA/dispatch.pid)
        state=$(awk '{print $3}' "/proc/$il_pid/stat" 2>/dev/null || :)
        if [[ -z "$state" || "$state" == Z ]]; then stamp il7ra_dispatch_ended_without_exit_marker; break; fi
    fi
    sleep 10
done
stamp waiting_host_idle
while :; do
  snap=$(nvidia-smi -i 0 --query-gpu=memory.free,utilization.gpu --format=csv,noheader,nounits || :)
  if [[ "$snap" =~ ^([0-9]+),[[:space:]]*0$ ]] && ((BASH_REMATCH[1] >= 76800)) && flock -n 8; then break; fi
  sleep 12
done
stamp "inference_started GPU=$snap"
"$python" -Bu run.py > run.log 2>&1
sha256sum -c --quiet RESULT-SHA256SUMS
stamp verified_result

#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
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
exec 8>../gpu.lock
trap finish EXIT
sha256sum -c --quiet INPUT-SHA256SUMS
stamp waiting_host_idle
while :; do
  snap=$(nvidia-smi -i 0 --query-gpu=memory.free,utilization.gpu --format=csv,noheader,nounits || :)
  if [[ "$snap" =~ ^([0-9]+),[[:space:]]*0$ ]] && ((BASH_REMATCH[1] >= 76800)) && flock -n 8; then
    break
  fi
  sleep 12
done
stamp "running GPU=$snap"
"$p" -Bu run.py > run.log 2>&1
flock -u 8
stamp GPU_released
"$p" -Bu finalize.py > finalize.log 2>&1
sha256sum -c --quiet ARCHIVE-SHA256SUMS
stamp verified_results

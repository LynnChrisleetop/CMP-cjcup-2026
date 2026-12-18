#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
read -r dependency < ../bridge/worker-56.pid
[[ "$dependency" =~ ^[0-9]+$ ]]
printf '{"stage":"waiting_for_gpu","dependency_pid":%s,"worker_pid":%s}\n' "$dependency" "$$" > queue-state.tmp
mv queue-state.tmp queue-state.json
while [[ -d "/proc/$dependency" ]]; do
    proc_status="$(ps -o stat= -p "$dependency" 2>/dev/null || true)"
    [[ -n "$proc_status" && "$proc_status" != Z* ]] || break
    sleep 10
done
printf '{"stage":"handed_to_gpu_worker","dependency_pid":%s,"worker_pid":%s}\n' "$dependency" "$$" > queue-state.tmp
mv queue-state.tmp queue-state.json
exec bash run.sh

#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
status=dispatch-status.json
utc() { date -u -Is; }
stamp() {
    printf '{"stage":"%s","supervisor_pid":%d,"updated_utc":"%s","gpu_memory_MiB":%d,"gpu_percent":%d,"exit_status":%s}\n' "$1" "$$" "$(utc)" "$memory" "$util" "$2" > "$status.pending"
    mv -- "$status.pending" "$status"
}
exec 9>dispatch.lock
flock -w 30 9 || exit 75
exec 8>../gpu.lock
idle_checks=0
previous=''
memory=0
util=0
while :; do
    query=$(nvidia-smi -i 0 --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits 2>/dev/null || :)
    if [[ "$query" =~ ^([0-9]+),[[:space:]]*([0-9]+)$ ]]; then
        memory=${BASH_REMATCH[1]}
        util=${BASH_REMATCH[2]}
        if ((memory <= 4096 && util == 0)); then
            idle_checks=$((idle_checks+1))
            now=checking_idle_baseline
        else
            idle_checks=0
            now=waiting_for_external_gpu_activity
        fi
    else
        idle_checks=0
        now=waiting_for_gpu_query
    fi
    if [[ "$now" != "$previous" ]]; then
        printf '%s %s memory=%s util=%s\n' "$(utc)" "$now" "$memory" "$util"
        previous=$now
    fi
    stamp "$now" null
    if ((idle_checks >= 1)) && flock -n 8; then
        break
    fi
    sleep 20
done
printf '%s GPU lock granted on zero-util snapshot and ample free memory; host external activity may recur\n' "$(utc)"
stamp active_archive_inference null
set +e
"$python" -Bu run-archive.py >> archive-run.log 2>&1 &
job=$!
echo "$job" > archive-run.pid
wait "$job"
code=$?
flock -u 8
if ((code == 0)); then
    stamp gpu_released_archive_complete "$code"
    "$python" -Bu finalize-archive.py >> archive-finalize.log 2>&1
    fcode=$?
    if ((fcode == 0)); then
        stamp complete 0
    else
        stamp gpu_released_archive_finalize_failed "$fcode"
        exit "$fcode"
    fi
else
    stamp gpu_released_archive_failed "$code"
fi
printf '%s terminal exit=%s\n' "$(utc)" "$code"
exit "$code"

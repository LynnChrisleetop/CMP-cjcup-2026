#!/usr/bin/env bash
set -uo pipefail
cd -- "$(dirname -- "$0")"
pid="$(cat first-queue.pid)"
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do
    sleep 5
done
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export CJ_ESM_PY="$p"
run() { local job="$1"; shift; bash run-stage.sh "$job" "$job/dispatcher.log" "$@"; }
run TL1A/rfd3 bash -c '
    set -e
    bash TL1A/rfd3/generate.sh
    bash TL1A/rfd3/screen-and-inverse.sh
    "$CJ_ESM_PY" -Bu evaluate.py "$PWD/TL1A/rfd3" TL1A independent
'
run IL7RA/alternate bash -c '
    set -e
    "$CJ_ESM_PY" -Bu IL7RA/alternate/launch-px.py
    "$CJ_ESM_PY" -Bu IL7RA/alternate/collect-px.py
    "$CJ_ESM_PY" -Bu evaluate.py "$PWD/IL7RA/alternate" IL7RA independent
'
run TL1A/bindcraft bash -c '
    set -e
    bash TL1A/bindcraft/generate.sh
    bash TL1A/bindcraft/screen-native.sh
    "$CJ_ESM_PY" -Bu evaluate.py "$PWD/TL1A/bindcraft" TL1A independent
'
touch SECOND_QUEUE_EXITED

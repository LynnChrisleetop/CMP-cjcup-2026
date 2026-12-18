#!/usr/bin/env bash
set -uo pipefail
cd -- "$(dirname -- "$0")"
pid="$(cat second-queue.pid)"
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do
    sleep 5
done
export CJ_ESM_PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
bash run-stage.sh IL7RA/alternate-boltz IL7RA/alternate-boltz/dispatcher.log bash -c '
    set -e
    "$CJ_ESM_PY" -Bu IL7RA/alternate-boltz/run.py
    "$CJ_ESM_PY" -Bu evaluate.py "$PWD/IL7RA/alternate-boltz" IL7RA independent
    "$CJ_ESM_PY" -Bu IL7RA/alternate-boltz/finish.py
'
touch THIRD_QUEUE_EXITED

#!/usr/bin/env bash
set -uo pipefail
cd -- "$(dirname -- "$0")"
pid="$(cat crossover/paper_schedule/worker.pid)"
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do
    sleep 5
done
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
bash run-stage.sh IL7RA/c25 IL7RA/c25/gpu-worker.log "$p" -Bu evaluate.py "$PWD/IL7RA/c25" IL7RA interface
bash run-crossover.sh history
touch FIRST_QUEUE_EXITED

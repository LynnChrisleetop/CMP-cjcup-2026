#!/bin/bash
set -e
cd "$(dirname "$0")"
pid=$(cat paired.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 4; done
export CJ_PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
bash run-stage.sh TL1A/alternate TL1A/alternate/dispatcher.log bash -c 'set -e; bash TL1A/alternate/generate.sh; "$CJ_PY" -Bu TL1A/alternate/collect.py; "$CJ_PY" -Bu evaluate.py "$PWD/TL1A/alternate" TL1A independent'

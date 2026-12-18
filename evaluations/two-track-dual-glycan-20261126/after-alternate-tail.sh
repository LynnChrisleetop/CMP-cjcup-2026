#!/usr/bin/env bash
set -eu
cd -- "$(dirname -- "$0")"
pid="$(cat alternate.pid)"
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 5; done
py=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
bash run-stage.sh TL1A/tail-contrast TL1A/tail-contrast/dispatcher.log \
 "$py" -Bu evaluate.py "$PWD/TL1A/tail-contrast" TL1A independent

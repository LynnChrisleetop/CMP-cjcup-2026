#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
fg_pid=$(cat stage1.pid)
while [[ -r /proc/$fg_pid/stat ]] && [[ $(awk '{print $3}' "/proc/$fg_pid/stat" 2>/dev/null || :) != Z ]]; do
    sleep 10
done
date --utc --iso-8601=seconds
if "$python" -Bu gate.py; then
    printf '%s\n' "$$" > stage2.pid
    exec "$python" -Bu run.py --resume
fi

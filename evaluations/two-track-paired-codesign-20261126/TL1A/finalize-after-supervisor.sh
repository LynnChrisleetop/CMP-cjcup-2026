#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
pid=$(cat supervisor.pid)
while [[ -r /proc/$pid/stat ]] && [[ $(awk '{print $3}' "/proc/$pid/stat" 2>/dev/null || :) != Z ]]; do
    sleep 10
done
date --utc --iso-8601=seconds
/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python -Bu finalize.py
sha256sum -c --quiet SHA256SUMS

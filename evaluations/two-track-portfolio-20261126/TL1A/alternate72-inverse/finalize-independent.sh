#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
pid=$(cat inference-dispatch.pid)
while [[ -r /proc/$pid/stat ]] && [[ $(awk '{print $3}' "/proc/$pid/stat" 2>/dev/null || :) != Z ]]; do sleep 20; done
/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python -Bu finalize-inference.py
sha256sum -c --quiet RESULT-SHA256SUMS

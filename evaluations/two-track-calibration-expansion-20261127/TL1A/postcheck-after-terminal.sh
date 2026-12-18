#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
pid=$(cat dispatch.pid)
while [[ -r /proc/$pid/stat ]] && [[ $(awk '{print $3}' "/proc/$pid/stat" 2>/dev/null || :) != Z ]]; do sleep 20; done
if [[ -f run.exit ]] && [[ $(cat run.exit) == 0 ]]; then
  /pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python -Bu postcheck-qualified.py
  sha256sum qualified-properties/summary.json > POSTCHECK-SHA256SUMS
fi

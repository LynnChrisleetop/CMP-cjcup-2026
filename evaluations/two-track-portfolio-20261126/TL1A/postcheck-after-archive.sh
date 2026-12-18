#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
worker=$(cat dispatch-archive.pid)
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
while [[ -r /proc/$worker/stat ]] && [[ $(awk '{print $3}' "/proc/$worker/stat" 2>/dev/null || :) != Z ]]; do sleep 20; done
date -u -Is
if "$python" -c 'import json,sys; state=json.load(open("archive-state.json"));sys.exit(not (state["stage"]=="complete" and "alt80_L78N" in state["qualified"]))'; then
    "$python" -Bu archive-glycan-check.py 86 87 88
    sha256sum archive-glycan-check.py archive-glycan-results-86-87-88.json archive-glycan-audit/expanded-seed{86,87,88}-joint.json > GLYCAN-SHA256SUMS
    sha256sum -c --quiet GLYCAN-SHA256SUMS
else
    echo 'No qualified archived L78N candidate for gate-level postcheck'
fi

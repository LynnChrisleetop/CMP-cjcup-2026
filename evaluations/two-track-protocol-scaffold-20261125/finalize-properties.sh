#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
"$p" -Bu cross-review.py
if [[ -f crossover/paper_schedule/decisions.json && ! -s crossover/paper_schedule/properties/summary.json ]]; then
    "$p" -Bu postcheck.py "$PWD/crossover/paper_schedule" TL1A > crossover/paper_schedule/property-worker.log 2>&1
fi
for phase in TL1A/rfd3 TL1A/bindcraft IL7RA/c25 IL7RA/alternate IL7RA/alternate-boltz; do
    [[ -f "$phase/decisions.json" ]] || continue
    "$p" -Bu postcheck.py "$PWD/$phase" "${phase%%/*}" > "$phase/property-worker.log" 2>&1
done

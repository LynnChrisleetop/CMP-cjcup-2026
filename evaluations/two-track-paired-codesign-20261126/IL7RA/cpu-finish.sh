#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
test -s whole-binder-audit.json
"$p" -Bu select-routes.py
if [[ -f geometry-stop ]]; then exit 0; fi
for d in route-*; do
  ./bindcraft-run.sh "$d/plan.json" --preflight > "$d/preflight.log" 2>&1
  test -s "$d/tool-preflight.json"
done
touch generation-ready

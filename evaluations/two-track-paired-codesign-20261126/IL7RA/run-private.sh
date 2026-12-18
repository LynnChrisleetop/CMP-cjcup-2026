#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
stage=initialize
stamp() { printf '%s\t%s\n' "$(date -Iseconds)" "$*" >> private-queue-state.tsv; }
finish() {
  local code=$?
  stamp "$stage exit=$code"
  python3 summarize.py
  exit "$code"
}
trap finish EXIT
for d in route-*; do
  stage="$d generation"
  stamp "$stage"
  if [[ "$d" == route-2 ]]; then
    ./bindcraft-run-grouped.sh "$d/plan.json" > "$d/generation.log" 2>&1
  else
    ./bindcraft-run.sh "$d/plan.json" >> "$d/generation.log" 2>&1
  fi
done
stage=geometry
stamp "$stage"
"$p" -Bu geometry.py > geometry.log 2>&1
if [[ "$(cat panel.json)" == '[]' ]]; then
  touch no-geometry-passes
  exit 0
fi
export PYTHONPATH=../../two-track-surface-direction-20261126:../../two-track-calibration-20261125/biohub-esm HF_HUB_OFFLINE=1
stage=monomer
stamp "$stage"
"$p" -Bu ../../two-track-surface-direction-20261126/monomer.py "$PWD" IL7RA > monomer.log 2>&1
stage=blind
stamp "$stage"
"$p" -Bu blind.py > blind.log 2>&1
if [[ -f decisions.json && "$(cat independent-finalists.json)" != '[]' ]]; then
  stage=properties-and-novelty
  stamp "$stage"
  "$p" -Bu ../../two-track-surface-direction-20261126/postcheck.py "$PWD" IL7RA > properties.log 2>&1
fi

#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
for d in IL7RA/tangent IL7RA/new-footprint; do
 test -d "$d" || continue
 (cd "$d"; sha256sum --check --quiet INPUT-SHA256SUMS)
 "$p" -Bu "$d/launch-px.py"
 "$p" -Bu "$d/collect-px.py"
 "$p" -Bu evaluate.py "$PWD/$d" IL7RA independent
 "$p" -Bu "$d/finish.py"
 (cd "$d"; sha256sum alternate-results.json geometry.json stage-counts.json ledger-proposals.json decisions.json generation-state.json panel.json > RESULTS-SHA256SUMS)
done

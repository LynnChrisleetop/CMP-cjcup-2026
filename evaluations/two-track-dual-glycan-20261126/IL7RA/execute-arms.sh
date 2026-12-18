#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
for arm in IL7RA/route-a IL7RA/route-b; do
 (cd "$arm"; sha256sum -c --quiet INPUT-SHA256SUMS)
 "$p" -Bu "$arm/launch-px.py"
 "$p" -Bu "$arm/collect-px.py"
 "$p" -Bu evaluate.py "$PWD/$arm" IL7RA independent
 "$p" -Bu "$arm/finish.py"
done

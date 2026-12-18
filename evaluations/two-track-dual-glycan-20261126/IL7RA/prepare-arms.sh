#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
for arm in route-a route-b; do
 "$p" -Bu "$arm/prepare.py" > "$arm/prepare.log" 2>&1 &
done
wait
for arm in route-a route-b; do
 (cd "$arm"; sha256sum -c --quiet INPUT-SHA256SUMS)
 "$p" -Bu "$arm/launch-px.py" --check-only
done

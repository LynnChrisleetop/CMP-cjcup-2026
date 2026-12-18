#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
"$p" -Bu prepare-routes.py
for d in tangent new-footprint; do
 test -d "$d" || continue
 "$p" -Bu "$d/launch-px.py" --check-only
 "$p" -Bu "$d/collect-px.py" --check-only
 (cd "$d"; sha256sum alternate-preregister.json launch-px.py collect-px.py finish.py pilot.json pxdesign-preflight.json > INPUT-SHA256SUMS)
done

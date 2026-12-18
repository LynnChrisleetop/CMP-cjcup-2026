#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export IL7_SOURCE_ARM=route-b
d=IL7RA/boltz-contrast
"$p" -Bu "$d/run.py"
"$p" -Bu evaluate.py "$PWD/$d" IL7RA independent
"$p" -Bu "$d/finish.py"

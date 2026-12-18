#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
if [[ -f SCREENING_COMPLETE ]]; then exit 0; fi
tool=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14
env CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=4 "$tool/modern-reuse-env/bin/python" -Bu screen_native.py > screening.log 2>&1
test -s panel.json
touch SCREENING_COMPLETE


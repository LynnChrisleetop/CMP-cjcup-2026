#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
exec 8> screening.lock
flock -n 8 || exit 75
if [[ -f SCREENING_COMPLETE && -f selected.json ]]; then exit 0; fi
export CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
tool=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14
test -f GENERATION_COMPLETE
echo "$$" > screening.pid
stage() {
    printf '{"stage":"%s","status_code":%d,"updated_utc":"%s"}\n' "$1" "$2" "$(date -Is --utc)" > screening-state.json.tmp
    mv screening-state.json.tmp screening-state.json
}
trap 'code=$?; (( code == 0 )) || stage failed "$code"' EXIT
stage running 0
"$tool/modern-reuse-env/bin/python" -u screen_and_inverse.py >> screening.log 2>&1
test -f selected.json
stage complete 0
touch SCREENING_COMPLETE

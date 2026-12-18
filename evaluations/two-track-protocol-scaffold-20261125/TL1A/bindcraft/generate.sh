#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
opt=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt
export JAX_PLATFORMS=cuda XLA_PYTHON_CLIENT_PREALLOCATE=false
export PYTHONPATH="$opt/BindCraft" MPLCONFIGDIR="$PWD/mpl" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export HF_HUB_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
test -s feature-preflight.json
exec 8> generate.lock
flock -n 8 || exit 75
if [[ -f GENERATION_COMPLETE ]]; then exit 0; fi
stamp() {
    printf '{"stage":"%s","status_code":%d,"updated_utc":"%s"}\n' "$1" "$2" "$(date -Is --utc)" > generation-state.json.tmp
    mv generation-state.json.tmp generation-state.json
}
date -Is --utc >> generator.log
stamp running 0
printf '%s\n' "$$" > generation.pid
code=0
timeout --signal=TERM --kill-after=20s 1800s "$opt/bindcraft-env/bin/python" -Bu design_native.py >> generator.log 2>&1 || code=$?
case "$code" in
  0) stamp complete 0 ;;
  124|137) stamp budget_exhausted "$code" ;;
  *) stamp failed "$code"; exit "$code" ;;
esac
touch GENERATION_COMPLETE


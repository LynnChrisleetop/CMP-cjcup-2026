#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tool=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14
test -s input-preflight.json
test -x "$tool/modern-reuse-env/bin/rfd3"
test -s "$tool/checkpoints/rfd3_full.ckpt"
export HF_HUB_OFFLINE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
exec 8> generate.lock
flock -n 8 || exit 75
if [[ -e GENERATION_COMPLETE ]] && [[ $(find raw -maxdepth 1 -name '*_model_0.cif.gz' | wc -l) -eq 4 ]]; then
    exit 0
fi
mkdir -p raw
stamp() {
    printf '{"stage":"%s","status_code":%d,"updated_utc":"%s"}\n' "$1" "$2" "$(date -Is --utc)" > generation-state.json.tmp
    mv generation-state.json.tmp generation-state.json
}
trap 'code=$?; (( code == 0 )) || stamp failed "$code"' EXIT
stamp running 0
printf '%s\n' "$$" > generation.pid
date -Is --utc >> generator.log
timeout --signal=TERM --kill-after=20s 1800s "$tool/modern-reuse-env/bin/rfd3" design "inputs=$PWD/design.json" "out_dir=$PWD/raw" \
    "ckpt_path=$tool/checkpoints/rfd3_full.ckpt" seed=69 diffusion_batch_size=1 n_batches=1 \
    compile_model=false compile_cuda_graphs=false inference_num_workers=0 >> generator.log 2>&1
[[ $(find raw -maxdepth 1 -name '*_model_0.cif.gz' | wc -l) -eq 4 ]]
stamp complete 0
touch GENERATION_COMPLETE

#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
tool=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
track="$PWD"
state="$track/queue-state.tsv"
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$1" >> "$state"; }
finish() {
    code=$?
    flock -u 8 2>/dev/null || :
    printf '%d\n' "$code" > "$track/run.exit.pending"
    mv "$track/run.exit.pending" "$track/run.exit"
    stamp "worker_exit=$code"
}
exec 9>dispatch.lock
flock -n 9 || exit 75
exec 8>../gpu.lock
trap finish EXIT
cd conditioned
sha256sum -c --quiet INPUT-SHA256SUMS
stamp waiting_host_idle
while :; do
    snapshot=$(nvidia-smi -i 0 --query-gpu=memory.free,utilization.gpu --format=csv,noheader,nounits || :)
    if [[ "$snapshot" =~ ^([0-9]+),[[:space:]]*0$ ]] && ((BASH_REMATCH[1] >= 76800)) && flock -n 8; then
        break
    fi
    sleep 12
done
stamp "generation_started GPU=$snapshot host_shared_load_may_recur"
export HF_HUB_OFFLINE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
mkdir -p raw
timeout --signal=TERM --kill-after=20s 900s "$tool/modern-reuse-env/bin/rfd3" design "inputs=$PWD/design.json" "out_dir=$PWD/raw"     "ckpt_path=$tool/checkpoints/rfd3_full.ckpt" seed=103220 diffusion_batch_size=1 n_batches=1     compile_model=false compile_cuda_graphs=false inference_num_workers=0 > generator.log 2>&1
stamp geometry_and_inverse
"$python" -Bu screen.py > screen.log 2>&1
"$python" -Bu prepare-inference-panel.py > panel.log 2>&1
stamp monomer_and_untemplated_complex
"$python" -Bu run-inference.py > inference-dispatch.log 2>&1
flock -u 8
stamp GPU_released
"$python" -Bu finalize-inference.py > finalize.log 2>&1
sha256sum -c --quiet RESULT-SHA256SUMS
stamp verified_results

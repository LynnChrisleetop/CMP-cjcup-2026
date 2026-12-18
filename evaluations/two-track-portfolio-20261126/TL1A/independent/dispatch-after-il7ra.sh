#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
tool=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14
bundle=../..
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
status=queue-state.tsv
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$1" >> "$status"; }
exec 9>generation-dispatch.lock
flock -n 9 || exit 75
test -s input-preflight.json
sha256sum -c --quiet INPUT-SHA256SUMS
stamp queued_after_il7ra
while [[ ! -s "$bundle/IL7RA/run.exit" ]]; do
    if [[ -s "$bundle/IL7RA/dispatch.pid" ]]; then
        il_pid=$(cat "$bundle/IL7RA/dispatch.pid")
        state=$(awk '{print $3}' "/proc/$il_pid/stat" 2>/dev/null || :)
        if [[ -z "$state" || "$state" == Z ]]; then
            stamp il7ra_dispatch_ended_without_exit_marker
            break
        fi
    fi
    sleep 20
done
if [[ -s "$bundle/IL7RA/run.exit" ]]; then stamp "il7ra_exit=$(cat "$bundle/IL7RA/run.exit")"; fi
exec 8>"$bundle/gpu.lock"
until flock -n 8; do sleep 20; done
while :; do
    row=$(nvidia-smi -i 0 --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits || :)
    if [[ "$row" =~ ^([0-9]+),[[:space:]]*0$ ]] && ((BASH_REMATCH[1] <= 4096)); then break; fi
    sleep 20
done
stamp generating_four_rfd3_prototypes
export HF_HUB_OFFLINE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
mkdir -p raw
set +e
timeout --signal=TERM --kill-after=20s 900s "$tool/modern-reuse-env/bin/rfd3" design "inputs=$PWD/design.json" "out_dir=$PWD/raw"     "ckpt_path=$tool/checkpoints/rfd3_full.ckpt" seed=8902 diffusion_batch_size=1 n_batches=1     compile_model=false compile_cuda_graphs=false inference_num_workers=0 > generator.log 2>&1
code=$?
flock -u 8
stamp "generator_exit=$code"
if ((code == 0)); then
    "$python" -Bu screen.py > screen.log 2>&1
    screen=$?
    stamp "screen_exit=$screen"
    exit "$screen"
fi
exit "$code"

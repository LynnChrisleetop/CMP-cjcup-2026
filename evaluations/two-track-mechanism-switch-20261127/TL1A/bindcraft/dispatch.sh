#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
envroot=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
stage=queue-state.tsv
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$1" >> "$stage"; }
finish() {
    code=$?
    flock -u 8 2>/dev/null || :
    printf '%d\n' "$code" > run.exit.pending
    mv run.exit.pending run.exit
    stamp "worker_exit=$code"
}
exec 9>dispatch.lock
flock -n 9 || exit 75
exec 8>../../gpu.lock
trap finish EXIT
sha256sum -c --quiet INPUT-SHA256SUMS
stamp queued_after_IL7RA_second_sequence
while [[ ! -s ../../IL7RA/second-sequence.exit ]]; do sleep 10; done
stamp "IL7RA_second_sequence_exit=$(cat ../../IL7RA/second-sequence.exit)"
while :; do
    snap=$(nvidia-smi -i 0 --query-gpu=memory.free,utilization.gpu --format=csv,noheader,nounits || :)
    if [[ "$snap" =~ ^([0-9]+),[[:space:]]*0$ ]] && ((BASH_REMATCH[1] >= 76800)) && flock -n 8; then break; fi
    sleep 12
done
stamp "native_trajectory_started GPU=$snap"
export PYTHONPATH="$envroot/BindCraft" JAX_PLATFORMS=cuda XLA_PYTHON_CLIENT_PREALLOCATE=false
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 HF_HUB_OFFLINE=1 MPLCONFIGDIR="$PWD/mpl"
set +e
timeout --signal=TERM --kill-after=20s 3900s "$envroot/bindcraft-env/bin/python" -Bu design_native.py > generator.log 2>&1
generator_exit=$?
set -e
printf '%d\n' "$generator_exit" > generation.exit
stamp "native_trajectory_exit=$generator_exit"
if ((generator_exit != 0)); then
    if ((generator_exit == 124 || generator_exit == 137)); then stamp native_budget_exhausted; fi
    exit "$generator_exit"
fi
unset PYTHONPATH
stamp geometry_and_sequence_preflight
"$python" -Bu screen.py > screen.log 2>&1
"$python" -Bu prepare-inference-panel.py > panel.log 2>&1
stamp monomer_then_untemplated_full_if_eligible
"$python" -Bu run-inference.py > inference-dispatch.log 2>&1
flock -u 8
stamp GPU_released
"$python" -Bu finalize-inference.py > finalize.log 2>&1
sha256sum -c --quiet RESULT-SHA256SUMS
stamp verified_results

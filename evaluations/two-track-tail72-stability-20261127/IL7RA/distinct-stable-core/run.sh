#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
tool=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14
export HF_HUB_OFFLINE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
stage=generate
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$*" >> worker-state.tsv; }
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv --loop-ms=1000 > gpu-trace.csv &
trace=$!
finish() {
 local code=$?
 kill "$trace" 2>/dev/null || :
 stamp "$stage exit=$code"
 if ! python3 summarize.py || ! python3 report.py; then code=1; fi
 exit "$code"
}
trap finish EXIT
stamp "$stage"
mkdir -p raw
if [[ ! -s generation-complete ]]; then
 date -u -Is > start-time.txt
 timeout --signal=TERM --kill-after=20s 900s "$tool/modern-reuse-env/bin/rfd3" design "inputs=$PWD/design.json" "out_dir=$PWD/raw" "ckpt_path=$tool/checkpoints/rfd3_full.ckpt" seed=9435 diffusion_batch_size=1 n_batches=1 compile_model=false compile_cuda_graphs=false inference_num_workers=0 > generation.log 2>&1
 find raw -maxdepth 1 -name '*.cif.gz' -print > generation-complete
 [[ "$(wc -l < generation-complete)" -eq 1 ]]
fi
stage=geometry
stamp "$stage"
"$p" -Bu screen-rfd3.py > screen.log 2>&1
"$p" -Bu choose.py initial
if [[ -s novelty-input.fasta ]]; then
 stage=novelty
 stamp "$stage"
 "$p" -Bu ../../../two-track-portfolio-20261126/evidence/novelty_round.py --track IL7RA --candidate-input "$PWD/novelty-input.fasta" --output "$PWD/novelty.json" > novelty.log 2>&1
 "$p" -Bu choose.py final
fi
if [[ "$(cat panel.json)" == '[]' ]]; then
 printf '{"track":"IL7RA","qualified":[],"reason":"No geometry and novelty eligible generated scaffold"}\n' > decisions.json
 exit 0
fi
export PYTHONPATH=../../../two-track-surface-direction-20261126:../../../../runs/TL1A/esmfold2-calibration-20261120/biohub-esm
stage=monomer
stamp "$stage"
"$p" -Bu monomer.py "$PWD" IL7RA > monomer.log 2>&1
stage=blind
stamp "$stage"
"$p" -Bu binders.py > blind.log 2>&1
if "$p" -c 'import json; import sys; sys.exit(not bool(json.load(open("decisions.json"))["qualified"]))'; then
 stage=properties
 stamp "$stage"
 "$p" -Bu postcheck.py "$PWD" IL7RA > properties.log 2>&1
fi

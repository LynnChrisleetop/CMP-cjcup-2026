#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
base=/pyg-vepfs/public/qlw/bohrium-competitions-20261116
prefix="$base/opt/boltzgen-v6-env"
python=/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12
export PYTHONPATH="$prefix/lib/python3.12/site-packages" HF_HUB_OFFLINE=1 HF_HOME="$base/cache/boltzgen-v6/huggingface" OMP_NUM_THREADS=4
export HF_HUB_DISABLE_XET=1
cli=("$python" "$prefix/bin/boltzgen"); cache="$base/cache/boltzgen-v6/models"
ckpt=../../../tl1a-new-epitope-20261123/new_epitope/checkpoints
"${cli[@]}" check design.yaml --output checked --cache "$cache"
if [[ "$#" -gt 0 ]]; then exit 0; fi
if [[ ! -f GENERATION_COMPLETE ]]; then
"${cli[@]}" run design.yaml --output outputs --protocol protein-anything --num_designs 2 --diffusion_batch_size 1 --devices 1 --use_kernels false --num_workers 1 --cache "$cache" --design_checkpoints "$ckpt/boltzgen1_diverse.ckpt" --inverse_fold_checkpoint "$ckpt/boltzgen1_ifold.ckpt" --folding_checkpoint "$ckpt/boltz2_conf_final.ckpt" --inverse_fold_avoid C --inverse_fold_num_sequences 2 --config design data.cfg.disulfide_prob=0.0 data.cfg.disulfide_on=false --steps design inverse_folding > generation.log 2>&1
touch GENERATION_COMPLETE
fi

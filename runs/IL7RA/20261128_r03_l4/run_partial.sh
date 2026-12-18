#!/bin/bash
# IL7RA r03 partial diffusion. Preregistered before launch.
set -euo pipefail
ROOT=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
RF=/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion
PY=/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python
OUT=$ROOT/runs/IL7RA/20261128_r03_l4
N=${1:-1}
START=${2:-0}
export PYTHONPATH=$RF
export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-1}
cd "$RF"
exec "$PY" -u scripts/run_inference.py \
  inference.output_prefix="$OUT/pd" \
  inference.input_pdb="$OUT/parent_binder_then_receptor.pdb" \
  inference.ckpt_override_path="$ROOT/vendor/rfdiffusion-weights/Complex_base_ckpt.pt" \
  inference.num_designs="$N" \
  inference.design_startnum="$START" \
  inference.write_trajectory=false \
  'contigmap.contigs=[85-85/0 A1-219]' \
  diffuser.T=50 \
  diffuser.partial_T=20 \
  'ppi.hotspot_res=[A54,A55,A56,A57,A58,A59,A60,A61,A80,A81,A82,A83,A84,A85,A138,A139,A192]'

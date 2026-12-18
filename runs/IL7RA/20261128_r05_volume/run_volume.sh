#!/bin/bash
set -euo pipefail
ROOT=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
RF=/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion
PY=/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python
OUT=$ROOT/runs/IL7RA/20261128_r05_volume
export PYTHONPATH=$RF
export CUDA_VISIBLE_DEVICES=1
cd "$RF"
exec "$PY" -u scripts/run_inference.py \
  inference.output_prefix="$OUT/bb" \
  inference.input_pdb="$OUT/binder85.pdb" \
  inference.ckpt_override_path="$ROOT/vendor/rfdiffusion-weights/Complex_base_ckpt.pt" \
  inference.num_designs=300 \
  inference.design_startnum=0 \
  inference.write_trajectory=false \
  'contigmap.contigs=[85-85]' \
  diffuser.T=50 \
  diffuser.partial_T=15

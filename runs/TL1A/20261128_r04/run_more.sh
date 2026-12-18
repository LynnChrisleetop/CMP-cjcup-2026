#!/bin/bash
set -euo pipefail
ROOT=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
RF=/pyg-vepfs/public/yw/algorithms/source_repos/RFdiffusion
PY=/pyg-vepfs/public/yw/algorithms/conda_envs/rfdiffusion/bin/python
OUT=$ROOT/runs/TL1A/20261128_r04
mkdir -p "$OUT"
export PYTHONPATH=$RF
export CUDA_VISIBLE_DEVICES=0
cd "$RF"
exec "$PY" -u scripts/run_inference.py \
  inference.output_prefix="$OUT/arm1_d_" \
  inference.input_pdb="$ROOT/targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb" \
  inference.ckpt_override_path="$ROOT/vendor/rfdiffusion-weights/Complex_base_ckpt.pt" \
  inference.num_designs=40 \
  inference.design_startnum=0 \
  inference.write_trajectory=false \
  'contigmap.contigs=[A17-180/0 B17-180/0 C17-180/0 45-60]' \
  'ppi.hotspot_res=[A35,A36,A37,A38,A39,A40]' \
  diffuser.T=50

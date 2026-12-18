#!/usr/bin/env bash
# Scale-up generation for the TNF-alpha VHH track.
#
# Runs one epitope spec through BoltzGen at a chosen batch size. Kept as a script
# rather than an inline command so the exact settings are recorded next to the
# outputs it produced.
#
# usage: design_batch.sh <spec.yaml> <out_dir> <num_designs> <diffusion_batch_size> [gpu]
set -euo pipefail

SPEC=$(realpath "$1")
OUT=$(realpath -m "$2")
NUM=${3:-60}
BATCH=${4:-1}
GPU=${5:-0}

E=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/boltzgen-v6-env
CUP=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
PY="$CUP/vendor/tnfa-vhh/python/cpython-3.12-linux-x86_64-gnu/bin/python3.12"
CK="$CUP/runs/TL1A/boltzgen-v6-pilot-20261118/checkpoints"
MOLS=$(ls /pyg-vepfs/public/qlw/bohrium-competitions-20261116/cache/boltzgen-v6/huggingface/hub/datasets--boltzgen--inference-data/snapshots/*/mols.zip | head -1)

export PYTHONPATH="$E/lib/python3.12/site-packages"
export HF_HOME=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/cache/boltzgen-v6/huggingface
export HF_HUB_CACHE=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/cache/boltzgen-v6/huggingface/hub

mkdir -p "$OUT"
cd "$CUP"

cat > "$OUT/invocation.txt" <<EOF
spec=$SPEC
out=$OUT
num_designs=$NUM
diffusion_batch_size=$BATCH
gpu=$GPU
steps=design inverse_folding
started=$(date -Is)
protocol=nanobody-anything
use_kernels=false
checkpoints=$CK
note=BoltzGen's own Boltz2 refolding (step 3) is skipped on purpose: selection is
     done by the official-metric ESMFold2 scorer, and the refold costs ~3 min per
     design while inverse folding costs ~3 s.
EOF

echo "=== START $(date -Is) spec=$SPEC num=$NUM batch=$BATCH gpu=$GPU ==="
CUDA_VISIBLE_DEVICES="$GPU" "$PY" -u -m boltzgen.cli.boltzgen run \
  "$SPEC" \
  --protocol nanobody-anything \
  --output "$OUT" \
  --num_designs "$NUM" \
  --diffusion_batch_size "$BATCH" \
  --devices 1 \
  --use_kernels false \
  --steps design inverse_folding \
  --moldir "$MOLS" \
  --design_checkpoints "$CK/boltzgen1_diverse.ckpt" "$CK/boltzgen1_adherence.ckpt" \
  --inverse_fold_checkpoint "$CK/boltzgen1_ifold.ckpt" \
  --folding_checkpoint "$CK/boltz2_conf_final.ckpt"
echo "=== EXIT $? $(date -Is) ==="

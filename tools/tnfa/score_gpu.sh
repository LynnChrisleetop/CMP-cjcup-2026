#!/usr/bin/env bash
# Thin wrapper that serialises ESMFold2 scoring per GPU with flock.
# Two scorers on one L4 (22 GiB) cannot both hold the model, and the failure mode
# is an OOM at load time rather than anything informative, so every scoring
# invocation should go through here.
#
# usage: score_gpu.sh <gpu_index> <extra score_esmfold2 args...>
set -u
GPU=$1; shift
PY=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
CUP=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
export PYTHONPATH="$CUP/runs/TL1A/esmfold2-calibration-20261120/biohub-esm"
cd "$CUP"
LOCK="/tmp/dsh-esmfold2-gpu${GPU}.lock"
export CUDA_VISIBLE_DEVICES=$GPU
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
exec flock -w 21600 "$LOCK" "$PY" -u tools/tnfa/score_esmfold2.py "$@"

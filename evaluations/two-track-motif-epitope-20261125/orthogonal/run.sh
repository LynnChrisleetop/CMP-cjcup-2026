set -euo pipefail
cd -- "$(dirname -- "$0")"
b=/pyg-vepfs/public/qlw/nf-pipelines/tools/boltz
export HF_HUB_OFFLINE=1 OMP_NUM_THREADS=4 CUDA_VISIBLE_DEVICES=0
"$b/.venv/bin/python" -B "$b/.venv/bin/boltz" predict inputs --out_dir results --cache "$b/boltz_cache" --model boltz2 --checkpoint "$b/boltz_cache/boltz2_conf.ckpt" --accelerator gpu --devices 1 --seed 64 --recycling_steps 3 --sampling_steps 75 --diffusion_samples 1 --output_format pdb --write_full_pae --num_workers 1 --no_kernels > inference.log 2>&1
touch COMPLETE

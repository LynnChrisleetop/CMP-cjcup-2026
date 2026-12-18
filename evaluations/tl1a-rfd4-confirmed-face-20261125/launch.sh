set -euo pipefail
pid=$(cat ../il7ra-independent-pilot-20261125/worker.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 15; done
export HF_HOME="$PWD/hf-cache" OMP_NUM_THREADS=4
timeout 1200 "$PWD/rfd4-reuse/bin/rfd4-generate" hf_ckpt_path="$PWD/rfd4-weights" inference_experiment=quickstart inputs="$PWD/rfd4-input.yaml" out_dir="$PWD/rfd4-design" num_replicates=4
touch RFD4_GENERATION_OK

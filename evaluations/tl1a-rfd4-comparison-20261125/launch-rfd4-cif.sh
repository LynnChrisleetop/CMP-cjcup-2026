set -euo pipefail
while kill -0 "$(cat rfd4-install.pid)" 2>/dev/null && ! test -f RFD4_ENV_OK; do sleep 10; done
test -f RFD4_ENV_OK
while kill -0 "$(cat rfd3.pid)" 2>/dev/null; do sleep 10; done
export HF_HOME="$PWD/hf-cache" OMP_NUM_THREADS=4
while ! test -f RFD4_WEIGHTS_OK && ! test -s hf-xet-snapshot.txt; do sleep 10; done
weights="$PWD/rfd4-weights"
if test -s hf-xet-snapshot.txt; then weights="$(cat hf-xet-snapshot.txt)"; fi
while ps -p 2417949 -o stat= | grep -Eq "^[^Z]"; do sleep 10; done
while ps -p "$(cat ../two-track-iteration-watch-20261125/worker.pid)" -o stat= | grep -Eq '^[^Z]'; do sleep 15; done
pid=$(cat ../two-track-symmetry-review-20261125/worker.pid)
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 15; done
timeout 1200 "$PWD/rfd4-reuse/bin/rfd4-generate" hf_ckpt_path="$weights" inference_experiment=quickstart inputs="$PWD/rfd4-input-cif.yaml" out_dir="$PWD/rfd4-design" num_replicates=4
touch RFD4_GENERATION_OK

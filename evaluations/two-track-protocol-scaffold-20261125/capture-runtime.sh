#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
project="$(cd ../.. && pwd)"
cal="$project/runs/TL1A/esmfold2-calibration-20261120"
esmbin=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
mkdir -p runtime
{
  printf 'repo_commit '
  git -C "$cal/biohub-esm" rev-parse HEAD
  printf 'target_inputs_sha256\n'
  sha256sum ../two-track-calibration-20261125/bridge/{TL1A,IL7RA}/inputs/{target.fasta,target.a3m,ipsae-pinned.py}
  printf 'gpu_metadata\n'
  nvidia-smi --query-gpu=name,uuid,driver_version,memory.total --format=csv,noheader
  printf 'python_packages\n'
  "$esmbin" -c 'import sys,importlib.metadata as m;print(sys.version.split()[0]);print({x:m.version(x) for x in ("torch","numpy","biopython","scipy")})'
} > runtime/environment.txt
(cd "$cal/weights-xet" && nice -n 10 sha256sum model-*.safetensors model.safetensors.index.json config.json ccd.pkl) > runtime/checkpoint-files.sha256.pending
mv runtime/checkpoint-files.sha256.pending runtime/checkpoint-files.sha256
touch runtime/PIN_COMPLETE

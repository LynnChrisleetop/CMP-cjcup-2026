#!/usr/bin/env bash
# Install ANARCI (IMGT antibody numbering) into a project-local venv.
# HMMER is taken from an existing environment rather than installed.
set -euo pipefail

ROOT=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026
ENV="$ROOT/vendor/tnfa-vhh/anarci-env"
HMMER=/pyg-vepfs/public/yw/algorithms/conda_envs/alphafold/bin
export PATH="$HMMER:$PATH"
export UV_CACHE_DIR=/pyg-vepfs/public/qlw/.uv-cache
export PIP_CACHE_DIR=/pyg-vepfs/public/qlw/.cache/pip

mkdir -p "$ROOT/vendor/tnfa-vhh"
cd "$ROOT/vendor/tnfa-vhh"

echo "== hmmscan =="
which hmmscan
hmmscan -h 2>&1 | head -2 || true

echo "== creating venv =="
uv venv "$ENV" --python 3.11 2>&1 | tail -3

echo "== installing anarci =="
VIRTUAL_ENV="$ENV" uv pip install --python "$ENV/bin/python" anarci 2>&1 | tail -8

echo "== smoke test =="
"$ENV/bin/python" - <<'PY'
from anarci import run_anarci
seq = "SEVQLLESGGGLVQAGDSLRLSCAASGRTFSAYAMGWFRQAPGKEREFVAAISWSGNSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAIYYCAARKPMYRVDISKGQNYDYWGQGTQVTVSS"
out = run_anarci([("8QF4_E", seq)], scheme="imgt", ncpu=1)
# out = (numbered, start, end, details)
numbering = out[0][0][0]
print("imgt numbering entries:", len(numbering))
cdrs = {"CDR1": [], "CDR2": [], "CDR3": []}
for (pos, ins), aa in numbering:
    if aa == "-":
        continue
    if isinstance(pos, int):
        if 27 <= pos <= 38:
            cdrs["CDR1"].append((pos, aa))
        elif 56 <= pos <= 65:
            cdrs["CDR2"].append((pos, aa))
        elif 105 <= pos <= 117:
            cdrs["CDR3"].append((pos, aa))
for k, v in cdrs.items():
    print(k, "".join(a for _, a in v), [p for p, _ in v])
PY
echo "== done =="

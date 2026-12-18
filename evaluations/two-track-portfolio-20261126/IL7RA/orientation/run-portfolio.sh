#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
export HF_HUB_OFFLINE=1
stage=generation
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv --loop-ms=1000 > gpu-trace.csv &
trace_pid=$!
stamp() { printf '%s\t%s\n' "$(date -Iseconds)" "$*" >> worker-state.tsv; }
finish() {
  local code=$?
  kill "$trace_pid" 2>/dev/null || :
  stamp "$stage exit=$code"
  if [[ -s summarize.py ]]; then python3 summarize.py; fi
  exit "$code"
}
trap finish EXIT
stamp "$stage"
"$p" -Bu generate.py > generation.log 2>&1
stage=geometry
stamp "$stage"
"$p" -Bu choose.py > choose.log 2>&1
stage=novelty
stamp "$stage"
python3 - <<'PYCODE'
import json
from pathlib import Path
entries=[a for a in json.load(open('generation-geometry.json')) if a['geometry_pass']]
Path('geometry-pass-novelty.fasta').write_text(''.join('>'+q['id']+'\n'+q['sequence']+'\n' for q in entries))
PYCODE
if [[ -s geometry-pass-novelty.fasta ]]; then
 if [[ ! -s geometry-pass-novelty.json ]]; then
  "$p" -Bu ../../evidence/novelty_round.py --track IL7RA --candidate-input "$PWD/geometry-pass-novelty.fasta" --output "$PWD/geometry-pass-novelty.json" > novelty.log 2>&1
 fi
 "$p" -Bu choose.py > choose.log 2>&1
fi
export PYTHONPATH=../../../two-track-surface-direction-20261126:../../../../runs/TL1A/esmfold2-calibration-20261120/biohub-esm
if [[ "$(cat panel.json)" == '[]' ]]; then
 printf '{"track":"IL7RA","qualified":[],"reason":"No qualified generation-stage family"}\n' > decisions.json
 exit 0
fi
stage=monomer
stamp "$stage"
"$p" -Bu ../../../two-track-surface-direction-20261126/monomer.py "$PWD" IL7RA > monomer.log 2>&1
stage=blind
stamp "$stage"
"$p" -Bu binders.py > blind.log 2>&1
if "$p" -c 'import json; import sys; sys.exit(not bool(json.load(open("decisions.json"))["qualified"]))'; then
  stage=properties-and-novelty
  stamp "$stage"
  "$p" -Bu ../../../two-track-surface-direction-20261126/postcheck.py "$PWD" IL7RA > properties.log 2>&1
fi

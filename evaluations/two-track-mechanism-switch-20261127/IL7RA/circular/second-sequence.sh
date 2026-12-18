#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
p=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
exec 8> ../../gpu.lock
flock 8
stamp() { printf '%s\t%s\n' "$(date -u -Is)" "$*" >> second-sequence-queue.tsv; }
stamp waiting_host_idle
while :; do
 active=$(nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader)
 util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | xargs)
 free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | xargs)
 if [[ "$util" == 0 ]] && [[ "$free" =~ ^[0-9]+$ ]] && (( free >= 76800 )); then break; fi
 sleep 1
done
stage=initialize
finish() {
 local rc=$?
 printf '%s\n' "$rc" > second-sequence.exit
 stamp "$stage exit=$rc"
 python3 summarize.py || :
 exit "$rc"
}
trap finish EXIT
stamp "running context=$active GPU=$util% free_MiB=$free"
python3 - <<'PYCODE'
import json
from pathlib import Path
p=Path('panel.json')
a=json.load(p.open())
rows=json.load(open('annotated-sequences.json'))
fold=json.load(open('monomer/results.json'))
assert len(a)==2 and not any(fold[q['id']]['passed'] for q in a)
primary=next(q for q in a if 'cycle_79_' in q['id'])
selected=[q for q in rows if q['novelty_decision']=='no_conflict_with_available_local_refs'
          and q['family']==primary['family'] and q['id']!=primary['id']]
assert len(selected)==1
Path('initial-panel.json').write_text(json.dumps(a,indent=2)+'\n')
p.write_text(json.dumps(a+selected,indent=2)+'\n')
PYCODE
export PYTHONPATH=../../../two-track-surface-direction-20261126:../../../../runs/TL1A/esmfold2-calibration-20261120/biohub-esm HF_HUB_OFFLINE=1
stage=monomer
stamp "$stage"
"$p" -Bu ../../../two-track-surface-direction-20261126/monomer.py "$PWD" IL7RA > monomer-second.log 2>&1
stage=blind
stamp "$stage"
"$p" -Bu binders.py > blind-second.log 2>&1
if "$p" -c 'import json; import sys; sys.exit(not bool(json.load(open("decisions.json"))["qualified"]))'; then
 stage=properties-and-novelty
 stamp "$stage"
 "$p" -Bu ../../../two-track-surface-direction-20261126/postcheck.py "$PWD" IL7RA > properties.log 2>&1
fi

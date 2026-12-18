set -euo pipefail
cd -- "$(dirname -- "$0")"
base=/pyg-vepfs/public/qlw/bohrium-competitions-20261116
uv=/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12
bg="$base/opt/boltzgen-v6-env"
PYTHONPATH="$bg/lib/python3.12/site-packages" CUDA_VISIBLE_DEVICES='' HF_HUB_OFFLINE=1 "$uv" "$bg/bin/boltzgen" check TL1A/design.yaml --output TL1A/checked --cache "$base/cache/boltzgen-v6/models" > TL1A/input-check.log 2>&1
python3 -u generate.py TL1A "$(realpath ../complete-queue.pid)" > TL1A/generation-worker.log 2>&1
python3 - <<'PY'
import json
from pathlib import Path
w=Path('.').resolve()
profiles=json.loads((w.parent/'bridge/profiles.json').read_text())
source=[w.parent/'independent/TL1A',w.parent/'TL1A-interface/inference']
cid=profiles['bridge_ids']['TL1A'][0]
for s in (61,62,63):
 for d in source:
  result=d/f'seed{s}'/cid
  if not (result/'result.json').is_file():continue
  data=json.loads((result/'result.json').read_text())
  assert data['protocol']=='history' and data['seed']==s and data['executed_sampling_steps']==134
  link=w/'TL1A'/f'seed{s}'/cid
  link.parent.mkdir(exist_ok=True)
  if not link.exists():link.symlink_to(result.resolve(),target_is_directory=True)
  break
PY
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
"$python" -u validate.py TL1A > TL1A/validation-worker.log 2>&1
"$python" -u diagnose-screen.py TL1A > TL1A/diagnostics.log 2>&1
"$python" -u properties.py TL1A > TL1A/properties.log 2>&1
touch COMPLETE

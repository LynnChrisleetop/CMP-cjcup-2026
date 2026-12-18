import os,sys,time,json,subprocess
from pathlib import Path
r=Path(__file__).resolve().parent
seed,weights=sys.argv[1:]
for _ in range(240):
 p=r.parent/'TL1A'/f'status-{seed}.json'
 if p.exists():
  state=json.loads(p.read_text())['stage']
  if state=='complete':break
  if state=='failed':raise RuntimeError('TL1A prediction failure')
 time.sleep(15)
else:raise TimeoutError('TL1A prediction')
name=json.loads((r/'selection.json').read_text())['id']
py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
subprocess.run([py,'-u',str(r/'esm/predict.py'),weights,name],check=True,env=dict(os.environ,ESM_SEED=seed,ESM_STATUS_FILE=f'status-{seed}.json'))

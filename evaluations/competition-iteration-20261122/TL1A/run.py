import os,json,subprocess,sys,time
from pathlib import Path
r=Path(__file__).resolve().parent
seed,weights=sys.argv[1:]
if seed=='47':
 for _ in range(90):
  p=r.parent/'IL7RA/status.json'
  if p.exists() and json.loads(p.read_text())['stage'] in ('complete','failed'):break
  time.sleep(5)
 else:raise TimeoutError('generation GPU still busy')
py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
subprocess.run([py,'-u',str(r/'predict.py'),weights,'alt80_R60K_L78Q'],check=True,env=dict(os.environ,ESM_SEED=seed,ESM_STATUS_FILE=f'status-{seed}.json'))

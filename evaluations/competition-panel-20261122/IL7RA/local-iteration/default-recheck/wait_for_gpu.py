import os,sys,time,json,subprocess
from pathlib import Path
q=Path(__file__).resolve().parent
root=q.parents[2]
seed=sys.argv[1]
status=root/'TL1A'/f'status-{seed}.json'
for _ in range(240):
 if status.exists():
  state=json.loads(status.read_text())['stage']
  if state=='complete':break
  if state=='failed':raise RuntimeError(f'TL1A seed {seed} failed; GPU availability unknown')
 time.sleep(15)
else:raise TimeoutError('TL1A GPU wait')
python='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
subprocess.run([python,'-u',str(q/'predict.py'),sys.argv[2],'OF3_seed43_01'],check=True,env=dict(os.environ,ESM_SEED=seed,ESM_STATUS_FILE=f'status-{seed}.json'))

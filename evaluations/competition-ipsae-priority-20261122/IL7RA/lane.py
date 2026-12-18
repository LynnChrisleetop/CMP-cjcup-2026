import os,json,sys,subprocess
from pathlib import Path
r=Path(__file__).resolve().parent
for x in json.loads((r/'selected.json').read_text()):
 sid=x['id'];d=r/sid
 for seed in (46,47):
  if seed==47:
   f=d/'seed46'/sid/'result.json'
   if json.loads(f.read_text())['ipSAE']['10']<.30:break
  with (d/f'run-{seed}.log').open('w') as f:
   subprocess.run([sys.argv[1],'-u',str(d/'predict.py'),sys.argv[2],sid],check=True,stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))
(r/'lane-complete.json').write_text('{"complete":true}')

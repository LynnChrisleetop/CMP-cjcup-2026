import os,json,sys,subprocess
from pathlib import Path
r=Path(__file__).resolve().parent
subprocess.run([sys.executable,str(r/'design.py')],check=True)
s=next(iter(json.loads((r/'inputs/sequences.json').read_text())))
for seed in (46,47):
 subprocess.run([sys.argv[1],'-u',str(r/'predict.py'),sys.argv[2],s],check=True,env=dict(os.environ,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))

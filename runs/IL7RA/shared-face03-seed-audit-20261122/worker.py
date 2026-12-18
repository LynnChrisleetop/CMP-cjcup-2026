import os,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
p,weights,*seeds=sys.argv[1:]
for s in seeds:
 subprocess.run([p,'-u',str(r/'predict.py'),weights,'shared_face_03'],env=dict(os.environ,ESM_SEED=s,ESM_STATUS_FILE=f'status-{s}.json'),check=True,cwd=r)

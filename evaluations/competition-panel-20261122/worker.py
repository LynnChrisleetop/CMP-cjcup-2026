from pathlib import Path
import subprocess,os,sys,json
r=Path(__file__).resolve().parent
p,weights,seed=sys.argv[1:]
for track in ('IL7RA','TL1A'):
 d=r/track
 ids=json.loads((d/'ids.json').read_text())
 subprocess.run([p,'-u',str(d/'predict.py'),weights,*ids],cwd=d,env=dict(os.environ,ESM_SEED=seed,ESM_STATUS_FILE=f'status-{seed}.json'),check=True)

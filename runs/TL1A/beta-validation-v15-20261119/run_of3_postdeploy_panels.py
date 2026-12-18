from pathlib import Path
import subprocess
r=Path(__file__).resolve().parent
for name in ['of3-beta-v15-postdeploy-20261119','of3-beta-rescue-v15-20261119']:
 with (r/(name+'.worker.log')).open('a') as f:
  subprocess.run(['python3','-u',str(r.parent/name/'run_of3.py')],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=10800)

import os,sys,time,subprocess
from pathlib import Path
r=Path(__file__).resolve().parent
for _ in range(120):
 if (r/'lane-complete.json').exists():break
 time.sleep(5)
else:raise TimeoutError('IL7RA first lane')
sid='il7_long_design_7_1';q=r/sid
for seed in (48,49):
 with (q/f'run-{seed}.log').open('w') as f:
  subprocess.run([sys.argv[1],'-u',str(q/'predict.py'),sys.argv[2],sid],cwd=q,stdout=f,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))
(r/'holdout-complete.json').write_text('{"complete":true}')

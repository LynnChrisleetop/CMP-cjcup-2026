import os,json,time,sys,subprocess
from pathlib import Path
r=Path(__file__).resolve().parent
for _ in range(180):
 if (r.parents[1]/'IL7RA/holdout-complete.json').exists():break
 time.sleep(5)
else:raise TimeoutError('IL7RA holdout')
sid=next(iter(json.loads((r/'inputs/sequences.json').read_text())))
for seed in (46,47):
 if seed==47 and json.loads((r/'seed46'/sid/'result.json').read_text())['ipSAE']['10']<.50:break
 subprocess.run([sys.argv[1],'-u',str(r/'predict.py'),sys.argv[2],sid],check=True,env=dict(os.environ,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))
(r/'lane-complete.json').write_text('{"complete":true}')

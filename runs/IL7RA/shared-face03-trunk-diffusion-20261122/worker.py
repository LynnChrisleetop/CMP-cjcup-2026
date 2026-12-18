import json,os,subprocess,sys,time
from pathlib import Path
r=Path(__file__).resolve().parent
py,weights,*jobs=sys.argv[1:]
for item in jobs:
    seed,diff=json.loads(item)
    label=f'd{diff}'
    if seed!=diff:
        for _ in range(300):
            p=r/f'status-d{diff}-{diff}.json'
            if p.exists():
                stage=json.loads(p.read_text())['stage']
                if stage=='complete':break
                if stage=='failed':raise RuntimeError(f'Donor {diff} failed')
            time.sleep(2)
        else:raise TimeoutError(diff)
    env=dict(os.environ,ESM_SEED=str(seed),MASK_MODE='default',MASK_DONOR='44',MASK_STAGE=label,DIFF_SOURCE=str(diff),ESM_STATUS_FILE=f'status-{label}-{seed}.json')
    subprocess.run([py,'-u',str(r/'predict.py'),weights,'shared_face_03'],env=env,check=True)

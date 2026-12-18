import json,os,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
py,weights,*jobs=sys.argv[1:]
for item in jobs:
    label,seed,region=json.loads(item)
    env=dict(os.environ,ESM_SEED=str(seed),MASK_MODE='default',MASK_DONOR='44',MASK_STAGE=label,MASK_REGION=json.dumps(region),ESM_STATUS_FILE=f'status-{label}-{seed}.json')
    subprocess.run([py,'-u',str(r/'predict.py'),weights,'shared_face_03'],env=env,check=True)

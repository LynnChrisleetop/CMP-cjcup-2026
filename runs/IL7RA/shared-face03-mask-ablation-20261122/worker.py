import os,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
py,weights,seed=sys.argv[1:]
for mode in ('default','off'):
    subprocess.run([py,'-u',str(r/'predict.py'),weights,'shared_face_03'],env=dict(os.environ,ESM_SEED=seed,MASK_MODE=mode,ESM_STATUS_FILE=f'status-{seed}-{mode}.json'),check=True)

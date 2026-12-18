import os,subprocess,sys,time,json
from pathlib import Path
r=Path(__file__).resolve().parent
py,weights,seed,donor=sys.argv[1:]
for stage,source in [('capture',seed),('swap',donor)]:
    if stage=='swap':
        peer=r/f'status-capture-{donor}.json'
        for _ in range(150):
            if peer.exists():
                state=json.loads(peer.read_text())['stage']
                if state=='failed': raise RuntimeError(f'Capture {donor} failed')
                if state=='complete': break
            time.sleep(2)
        else: raise TimeoutError(f'Capture {donor} did not finish')
    subprocess.run([py,'-u',str(r/'predict.py'),weights,'shared_face_03'],check=True,env=dict(os.environ,ESM_SEED=seed,MASK_MODE='default',MASK_DONOR=source,MASK_STAGE=stage,ESM_STATUS_FILE=f'status-{stage}-{seed}.json'))

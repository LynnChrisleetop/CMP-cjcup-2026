import os,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
for seed in (46,47):
 subprocess.run([sys.argv[1],'-u',str(r/'predict.py'),sys.argv[2],'alt80_R60K_L78N'],check=True,env=dict(os.environ,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))

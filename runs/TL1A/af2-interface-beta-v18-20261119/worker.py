import subprocess,os,sys
from pathlib import Path
r=Path(__file__).resolve().parent
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES=sys.argv[1],AF_MODELS='1,3',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118')
for sid in sys.argv[2:]:
 d=r/sid;d.mkdir(exist_ok=True)
 with (d/'run.log').open('w') as f:
  code=subprocess.call([sys.executable,str(r/'run_standard.py'),sid],stdout=f,stderr=subprocess.STDOUT,env=env)
 if code: raise SystemExit(code)

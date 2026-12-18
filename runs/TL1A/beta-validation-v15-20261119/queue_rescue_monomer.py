
from pathlib import Path
import json,subprocess,os,time
r=Path(__file__).resolve().parent
deadline=time.time()+1200
while not (r/'fold-rescue/selected.json').exists():
 if time.time()>deadline:raise RuntimeError('proposal generation deadline')
 time.sleep(5)
free=int(subprocess.check_output(['nvidia-smi','-i','0','--query-gpu=memory.free','--format=csv,noheader,nounits'],text=True).strip())
assert free>=10000,free
env={**os.environ,'CUDA_VISIBLE_DEVICES':'0','XLA_PYTHON_CLIENT_PREALLOCATE':'false','XLA_PYTHON_CLIENT_MEM_FRACTION':'0.30','TF_FORCE_UNIFIED_MEMORY':'0','OMP_NUM_THREADS':'4','TMPDIR':'/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118'}
with (r/'fold-rescue-monomer.log').open('w') as f:
 x=subprocess.run(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'run_rescue_monomer.py')],env=env,stdout=f,stderr=subprocess.STDOUT,cwd=r,timeout=3600)
assert x.returncode==0,x.returncode

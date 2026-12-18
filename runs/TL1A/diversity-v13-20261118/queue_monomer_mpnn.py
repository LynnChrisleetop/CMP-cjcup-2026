from pathlib import Path
import os,json,time,subprocess,sys
r=Path(__file__).resolve().parent
while not (r/'af2-mpnn-selected-complete.json').exists():time.sleep(10)
d=r/'monomer-validation';env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='1',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TF_FORCE_UNIFIED_MEMORY='0',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118')
with (d/'mpnn-run.log').open('w') as f:subprocess.run([sys.executable,str(d/'run_monomer.py'),'alt80_mpnn_3_0_t0_s1'],cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)

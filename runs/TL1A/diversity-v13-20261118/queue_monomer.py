from pathlib import Path
import os,json,subprocess,sys,time
r=Path(__file__).resolve().parent
while not (r/'af2-gpu0-complete.json').exists():
 for f in (r.parent/'af2-diversity-v13-20261118').glob('fhl96*/status.json'):
  if json.loads(f.read_text())['stage']=='failed':raise RuntimeError('AF2 failure; inspect before monomer queue')
 time.sleep(10)
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='0',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TF_FORCE_UNIFIED_MEMORY='0',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118')
d=r/'monomer-validation'
with (d/'run.log').open('w') as log:subprocess.run([sys.executable,str(d/'run_monomer.py'),'alt80_design_3_0'],cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)

from pathlib import Path
import json,subprocess,os,sys,time,shutil
r=Path(__file__).resolve().parent;sid,dep,gpu=sys.argv[1:]
while True:
 state=json.loads((r/dep/'status.json').read_text())['stage']
 if state=='complete':break
 if state=='failed':raise RuntimeError('dependency failed')
 time.sleep(15)
out=r/sid
for name in ['results.json','status.json','run-settings.json']:shutil.copy2(out/name,out/('screen-'+name))
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES=gpu,PYTHONPATH=str(r/'vendor'),AF_MODELS='1,2,3,4,5',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TF_FORCE_UNIFIED_MEMORY='0',TF_CPP_MIN_LOG_LEVEL='2',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118',OMP_NUM_THREADS='8',OPENBLAS_NUM_THREADS='8',TF_NUM_INTRAOP_THREADS='4',TF_NUM_INTEROP_THREADS='2')
with (out/'run-full.log').open('w') as log:
 proc=subprocess.Popen(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'run_standard.py'),sid],cwd=r,env=env,stdout=log,stderr=subprocess.STDOUT)
 (out/'pid.txt').write_text(str(proc.pid));sys.exit(proc.wait())

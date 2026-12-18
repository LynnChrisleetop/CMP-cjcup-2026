from pathlib import Path
import json,os,subprocess,sys,datetime
r=Path(__file__).resolve().parent
gpu=sys.argv[1];jobs=sys.argv[2:]
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES=gpu,PYTHONPATH=str(r/'vendor'),AF_MODELS='1,2,3,4,5',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TF_FORCE_UNIFIED_MEMORY='0',TF_CPP_MIN_LOG_LEVEL='2',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118',OMP_NUM_THREADS='8',OPENBLAS_NUM_THREADS='8',TF_NUM_INTRAOP_THREADS='4',TF_NUM_INTEROP_THREADS='2')
for sid in jobs:
 out=r/sid;out.mkdir(exist_ok=True)
 with (out/'run.log').open('w') as log:
  p=subprocess.Popen(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'run_standard.py'),sid],cwd=r,env=env,stdout=log,stderr=subprocess.STDOUT)
  (out/'pid.txt').write_text(str(p.pid));rc=p.wait()
 if rc:sys.exit(rc)

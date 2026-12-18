from pathlib import Path
import json,time,subprocess,os,sys
r=Path(__file__).resolve().parent;out=r/'d20_v10_05';out.mkdir(exist_ok=True)
(out/'status.json').write_text(json.dumps({'stage':'queued','dependency':'d20_v10_04 full five models'}))
while True:
 d=json.loads((r/'d20_v10_04/status.json').read_text())
 if d['stage']=='complete' and d.get('models')==5:break
 if d['stage']=='failed':raise RuntimeError('preceding run failed')
 time.sleep(15)
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='0',PYTHONPATH=str(r/'vendor'),AF_MODELS='1,3',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TF_FORCE_UNIFIED_MEMORY='0',TF_CPP_MIN_LOG_LEVEL='2',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118',OMP_NUM_THREADS='8',OPENBLAS_NUM_THREADS='8',TF_NUM_INTRAOP_THREADS='4',TF_NUM_INTEROP_THREADS='2')
with (out/'run.log').open('w') as log:
 proc=subprocess.Popen(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'run_standard.py'),'d20_v10_05'],cwd=r,env=env,stdout=log,stderr=subprocess.STDOUT);(out/'pid.txt').write_text(str(proc.pid));sys.exit(proc.wait())

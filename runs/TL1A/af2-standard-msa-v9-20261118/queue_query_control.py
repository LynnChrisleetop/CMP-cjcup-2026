from pathlib import Path
import subprocess,os,json,time,datetime,sys
r=Path(__file__).resolve().parent
sid,pre,gpu=sys.argv[1:]
out=r/sid;out.mkdir(exist_ok=True)
def state(stage,**kw):(out/'status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
state('waiting_gpu',dependency=pre)
while True:
 d=json.loads((r/pre/'status.json').read_text())
 if d['stage']=='complete':break
 if d['stage']=='failed':state('failed',error='Preceding validation failed; GPU queue halted');sys.exit(1)
 time.sleep(15)
env=os.environ.copy()
env.update(CUDA_VISIBLE_DEVICES=gpu,PYTHONPATH=str(r/'vendor'),AF_MODELS='1',AF_MSA_MODE='query_only',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TF_FORCE_UNIFIED_MEMORY='0',TF_CPP_MIN_LOG_LEVEL='2',TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118',OMP_NUM_THREADS='8',OPENBLAS_NUM_THREADS='8',TF_NUM_INTRAOP_THREADS='4',TF_NUM_INTEROP_THREADS='2')
with (out/'run.log').open('w') as log:
 proc=subprocess.Popen(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'run_standard.py'),sid],env=env,cwd=r,stdout=log,stderr=subprocess.STDOUT)
 (out/'worker.pid').write_text(str(proc.pid));sys.exit(proc.wait())

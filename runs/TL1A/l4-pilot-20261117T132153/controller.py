from pathlib import Path
import subprocess,os,json,time,datetime
r=Path(__file__).resolve().parent
base=r.parents[5]
p=r.parents[2]
e=base/'opt/bindcraft-env'
bundle=p/'reports/bundles/TL1A_shared_20261117'
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='0',JAX_PLATFORMS='cuda',XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.85',TMPDIR=str(r/'tmp'),MPLCONFIGDIR=str(r/'cache'),XDG_CACHE_HOME=str(r/'cache'),PYTHONDONTWRITEBYTECODE='1',LD_LIBRARY_PATH=str(e/'lib')+':'+env.get('LD_LIBRARY_PATH',''),PATH=str(e/'bin')+':'+env['PATH'],OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',BC_SOURCE=str(base/'opt/BindCraft'),BC_PARAMS=str(base/'root/.cache/changjiang-cup-2026/af2-params'),BC_PYTHON=str(e/'bin/python'),BC_OUTPUT=str(r/'output'))
def status(**kw):
 kw['time_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();(r/'status.json').write_text(json.dumps(kw,indent=2))
try:
 status(stage='runtime_smoke')
 with (r/'smoke.log').open('w') as f:
  result=subprocess.run([str(e/'bin/python'),str(r/'smoke.py'),str(r/'smoke-results.json')],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=180)
 if result.returncode: raise RuntimeError('Runtime smoke failed: '+str(result.returncode))
 status(stage='bounded_design_running',max_seconds=7200,max_attempts=2)
 start=time.monotonic()
 with (r/'launcher.log').open('w') as f,(r/'gpu-usage.csv').open('w') as stats:
  proc=subprocess.Popen(['timeout','--signal=TERM','--kill-after=60s','7500','bash',str(bundle/'run.sh')],env=env,stdout=f,stderr=subprocess.STDOUT)
  (r/'launcher-pid.txt').write_text(str(proc.pid))
  while proc.poll() is None:
   s=subprocess.run(['nvidia-smi','--id=0','--query-gpu=timestamp,index,memory.used,utilization.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=20)
   stats.write(s.stdout);stats.flush();time.sleep(15)
  rc=proc.returncode
 status(stage='finished',exit_code=rc,elapsed_seconds=round(time.monotonic()-start,2))
except Exception as ex:
 status(stage='failed',error=str(ex))
 raise

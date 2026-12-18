from pathlib import Path
import subprocess,time,json,sys,traceback,os
r=Path('/trisol/output'); c=r/'checkpoint-0001';c.mkdir(exist_ok=True);q=r/'queue';q.mkdir(exist_ok=True)
print('PYTHON',sys.executable,flush=True)
for d in ['/trisol/input/model','/trisol/input/models/model-0','/trisol/input/datasets/ds-0','/opt','/app']:
 p=Path(d)
 if p.exists():print('DIR',d,[x.name for x in p.iterdir()],flush=True)
print(subprocess.run(['nvidia-smi','--query-gpu=name,memory.total','--format=csv'],capture_output=True,text=True).stdout,flush=True)
deadline=time.monotonic()+14400
while time.monotonic()<deadline:
 if (r/'FINISH').exists():break
 for f in sorted(q.glob('*.json')):
  done=f.with_suffix('.done.json')
  if done.exists():continue
  spec=json.loads(f.read_text()); start=time.time();out=c/spec['name'];out.mkdir(exist_ok=True)
  with (out/'run.log').open('w') as log:
   try:
    x=subprocess.run(spec['argv'],cwd=spec.get('cwd',str(out)),env={**os.environ,**spec.get('env',{})},stdout=log,stderr=subprocess.STDOUT,timeout=spec.get('timeout',7200))
    result={'returncode':x.returncode,'seconds':time.time()-start}
   except Exception as e:result={'error':str(e),'seconds':time.time()-start}
  done.write_text(json.dumps(result));print('TASK',spec['name'],result,flush=True)
 time.sleep(3)
(c/'COMPLETE').write_text('completed controlled tool integration session')
print('SESSION_FINISHED',flush=True)

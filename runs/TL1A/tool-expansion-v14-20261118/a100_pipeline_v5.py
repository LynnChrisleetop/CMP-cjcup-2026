
from pathlib import Path
import sys,json,time
import a100_rpc as rpc
r=Path(__file__).resolve().parent
def status(name):
 raw=rpc.execute("from pathlib import Path;p=Path('/trisol/output/checkpoint-0001/"+name+"/status.json');print(p.read_text() if p.exists() else '{}')")
 return json.loads(raw.split('\nexit_code:')[0].strip())
def wait(name,limit):
 start=time.time()
 while time.time()-start<limit:
  x=status(name)
  if x:
   (r/'a100-pipeline-status.json').write_text(json.dumps({'stage':name,**x}))
   if x.get('returncode')!=0:raise RuntimeError(name+': '+str(x))
   return
  time.sleep(30)
 raise RuntimeError(name+' monitoring deadline')
stages=[
 ('setup-rfd3',['python','/trisol/output/setup_a100_rfd3.py'],{},2400,None),
 ('esm-panel',['/trisol/output/modern-env/bin/python','/trisol/output/checkpoint-0001/panel/run_esm_panel.py','--root','/trisol/output/checkpoint-0001/panel','--model','/trisol/input/model'],{'HF_HUB_OFFLINE':'1','TRANSFORMERS_OFFLINE':'1','ESMCFOLD_CCD_PATH':'/trisol/input/model/ccd.pkl','OMP_NUM_THREADS':'8'},5400,None),
 ('rfd3-panel',['python','/trisol/output/checkpoint-0001/run_a100_rfd3.py'],{},2700,None)
]
try:
 wait('setup-v5',2400)
 for name,argv,env,timeout,cwd in stages:
  print('starting',name,flush=True);rpc.enqueue(name,argv,env,timeout,cwd)
  (r/'a100-pipeline-status.json').write_text(json.dumps({'stage':name,'status':'running'}))
  wait(name,timeout+120)
 (r/'a100-pipeline-status.json').write_text(json.dumps({'stage':'panels_complete','status':'awaiting_archive'}))
 print('panels complete',flush=True)
except Exception as e:
 (r/'a100-pipeline-error.json').write_text(json.dumps({'error':str(e)}));raise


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

try:
 wait('rfd3-pin-atomworks301',720)
 rpc.enqueue('rfd3-panel-v3',['python','/trisol/output/checkpoint-0001/run_a100_rfd3.py'],{},2700)
 wait('rfd3-panel-v3',3000)
 print('starting esm-full-panel',flush=True)
 rpc.enqueue('esm-full-panel',['/trisol/output/modern-env/bin/python','/trisol/output/checkpoint-0001/panel/run_esm_panel.py','--root','/trisol/output/checkpoint-0001/panel-full','--model','/trisol/input/model','--loops','20','--steps','200'],{'HF_HUB_OFFLINE':'1','TRANSFORMERS_OFFLINE':'1','ESMCFOLD_CCD_PATH':'/trisol/input/model/ccd.pkl','OMP_NUM_THREADS':'8'},5400)
 wait('esm-full-panel',5520)
 print('starting esm-full-score',flush=True)
 rpc.enqueue('esm-full-score',['/trisol/output/modern-env/bin/python','/trisol/output/checkpoint-0001/score_new_engines.py','--root','/trisol/output/checkpoint-0001/panel-full','--scorer','/trisol/output/checkpoint-0001/ipsae-pinned.py'],{'OMP_NUM_THREADS':'4'},600)
 wait('esm-full-score',720)
 (r/'a100-pipeline-status.json').write_text(json.dumps({'stage':'panels_complete','status':'awaiting_archive'}))
 print('panels complete',flush=True)
except Exception as e:
 (r/'a100-full-pipeline-error.json').write_text(json.dumps({'error':str(e)}));raise

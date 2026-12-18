
from pathlib import Path
import json,time,subprocess,traceback
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116');af=str(base/'opt/bindcraft-env/bin/python');bg=str(base/'opt/boltzgen-v6-env/bin/python')
def state(stage,**kw):
 (r/'pipeline-status.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2));print(stage,kw,flush=True)
try:
 assert json.loads((r/'fold-screen-selection.json').read_text())
 state('exploratory_monomer_screen')
 workers=[]
 for i in [0,1]:
  f=(r/f'monomer-{i}.log').open('w');workers.append(subprocess.Popen([af,'-u',str(r/'run_monomer.py'),str(i)],stdout=f,stderr=subprocess.STDOUT))
 for p in workers:assert p.wait(timeout=7200)==0
 subprocess.run([bg,str(r/'aggregate_fold_screen.py')],check=True)
 chosen=json.loads((r/'selected-complex.json').read_text())
 if not chosen:state('no_fold_pass');raise SystemExit(0)
 state('preparing_complex')
 subprocess.run(['python3',str(r/'prepare_complex_validation.py')],check=True)
 plan=json.loads((r/'plan.json').read_text());ap=Path(plan['AF2']['path']);op=Path(plan['OF3']['path']);ids=list(plan['prediction_sequences'])
 pids={}
 for i in [0,1]:
  subset=ids[i::2]
  if not subset:continue
  f=(r/f'af2-worker-{i}.log').open('w')
  p=subprocess.Popen([af,'-u',str(ap/'worker.py'),str(i),*subset],stdout=f,stderr=subprocess.STDOUT);pids[f'AF2_{i}']=p.pid
 for key,script,python in [('OF3',op/'run_of3.py','python3'),('monitor',r/'monitor.py','python3'),('sequence_screen',r/'screen_sequences.py',af)]:
  f=(r/(key+'.log')).open('w');p=subprocess.Popen([python,'-u',str(script)],stdout=f,stderr=subprocess.STDOUT);pids[key]=p.pid
 (r/'validation-workers.json').write_text(json.dumps(pids,indent=2))
 state('complex_validation_running',new_sequences=len(ids),workers=pids)
except SystemExit:raise
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

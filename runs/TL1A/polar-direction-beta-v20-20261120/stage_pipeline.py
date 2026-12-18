
from pathlib import Path
import json,time,subprocess,traceback
r=Path(__file__).resolve().parent;base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
af=str(base/'opt/bindcraft-env/bin/python');bg=str(base/'opt/boltzgen-v6-env/bin/python')
def state(stage,**kw):
 (r/'pipeline-status.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2));print(stage,kw,flush=True)
def run(name,py,timeout=3600):
 state(name)
 with (r/(name+'.log')).open('w') as f:subprocess.run([py,'-u',str(r/name)],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=timeout)
try:
 state('waiting_monomer')
 deadline=time.time()+7200
 while time.time()<deadline:
  states=[json.loads((r/'fold-screen'/f'status-{i}.json').read_text()) for i in [0,1] if (r/'fold-screen'/f'status-{i}.json').exists()]
  if any(x['stage']=='failed' for x in states):raise RuntimeError('Monomer worker failed')
  if len(states)==2 and all(x['stage']=='complete' for x in states):break
  time.sleep(15)
 else:raise TimeoutError('Monomer wait exceeded')
 run('aggregate_fold_screen.py',bg)
 chosen=json.loads((r/'selected-complex.json').read_text())
 if not chosen:state('no_fold_pass');raise SystemExit(0)
 run('screen_final_polar.py',af)
 if not json.loads((r/'selected-complex.json').read_text()):state('no_robust_polar_pass');raise SystemExit(0)
 run('prepare_complex_validation.py','python3')
 plan=json.loads((r/'plan.json').read_text());ap=Path(plan['AF2']['path']);op=Path(plan['OF3']['path']);ids=list(plan['prediction_sequences']);pids={}
 for i in [0,1]:
  subset=ids[i::2]
  if not subset:continue
  f=(r/f'af2-worker-{i}.log').open('w');p=subprocess.Popen([af,'-u',str(ap/'worker.py'),str(i),*subset],stdout=f,stderr=subprocess.STDOUT);pids[f'AF2_{i}']=p.pid
 for key,script,py in [('OF3',op/'run_of3.py','python3'),('monitor',r/'monitor.py','python3'),('sequence_screen',r/'screen_sequences.py',af)]:
  f=(r/(key+'.log')).open('w');p=subprocess.Popen([py,'-u',str(script)],stdout=f,stderr=subprocess.STDOUT);pids[key]=p.pid
 (r/'validation-workers.json').write_text(json.dumps(pids,indent=2));state('complex_validation_running',new_sequences=len(ids),workers=pids)
except SystemExit:raise
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

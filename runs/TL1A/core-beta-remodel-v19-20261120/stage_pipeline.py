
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
 state('waiting_corrected_remodel')
 deadline=time.time()+3600
 while time.time()<deadline:
  states=[json.loads((r/('remodel2-seed'+s)/'status.json').read_text()) for s in ['1911','1912'] if (r/('remodel2-seed'+s)/'status.json').exists()]
  if any(x['stage']=='failed' for x in states):raise RuntimeError('RFD3 worker failed')
  if len(states)==2 and all(x['stage']=='complete' for x in states):break
  time.sleep(15)
 else:raise TimeoutError('RFD3 wait exceeded')
 run('screen_geometry_v2.py',bg)
 if not json.loads((r/'selected-backbones.json').read_text()):state('no_geometry_pass');raise SystemExit(0)
 run('design_sequences.py',bg)
 state('monomer_screen')
 workers=[]
 for i in [0,1]:
  f=(r/f'monomer-{i}.log').open('w');workers.append(subprocess.Popen([af,'-u',str(r/'run_monomer.py'),str(i)],stdout=f,stderr=subprocess.STDOUT))
 for p in workers:assert p.wait(timeout=7200)==0
 run('aggregate_fold_screen.py',bg)
 chosen=json.loads((r/'selected-complex.json').read_text())
 if not chosen:state('no_fold_pass');raise SystemExit(0)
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


from pathlib import Path
import json,time,subprocess,traceback
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
af=str(base/'opt/bindcraft-env/bin/python');bg=str(base/'opt/boltzgen-v6-env/bin/python')
def state(stage,**kw):
 (r/'pipeline-status.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2));print(stage,kw,flush=True)
try:
 state('interface_design')
 while True:
  paths=[r/'docked'/x/'status.json' for x in ['v17_bb06','v17_bb03','v17_bb12']]
  states=[json.loads(p.read_text()) for p in paths if p.exists()]
  if any(x['stage']=='failed' for x in states):raise RuntimeError('Interface worker failed')
  if len(states)==3 and all(x['stage']=='complete' for x in states):break
  time.sleep(15)
 subprocess.run([af,str(r/'select_interfaces_docked.py')],check=True)
 selected=json.loads((r/'fold-screen-selection.json').read_text())
 if not selected:state('no_interface_gate_pass');raise SystemExit(0)
 state('monomer_screen',sequences=len(selected))
 workers=[]
 for i in [0,1]:
  f=(r/f'monomer-{i}.log').open('w');p=subprocess.Popen([af,'-u',str(r/'run_monomer.py'),str(i)],stdout=f,stderr=subprocess.STDOUT);workers.append(p)
 for p in workers:assert p.wait(timeout=7200)==0
 subprocess.run([bg,str(r/'aggregate_fold_screen.py')],check=True)
 state('fold_screen_complete',selected=len(json.loads((r/'selected-complex.json').read_text())))
except SystemExit:raise
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

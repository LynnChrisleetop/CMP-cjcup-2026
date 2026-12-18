
from pathlib import Path
import json,time,subprocess,traceback
r=Path(__file__).resolve().parent;base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
af=str(base/'opt/bindcraft-env/bin/python');bg=str(base/'opt/boltzgen-v6-env/bin/python')
def state(stage,**kw):(r/'pipeline-status.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2));print(stage,kw,flush=True)
try:
 state('waiting_RFD3')
 while True:
  states=[json.loads((r/('rfd3-seed'+s)/'status.json').read_text()) for s in ['2001','2002']]
  if any(x['stage']=='failed' for x in states):raise RuntimeError('RFD3 failure')
  if all(x['stage']=='complete' for x in states):break
  time.sleep(15)
 state('geometry_screen')
 with (r/'geometry-screen.log').open('w') as f:subprocess.run([bg,'-u',str(r/'screen_geometry.py')],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1200)
 if not json.loads((r/'geometry-qualified.json').read_text()):state('no_geometry_pass');raise SystemExit(0)
 state('native_polar_screen');workers=[]
 for i in [0,1]:
  f=(r/f'native-polar-{i}.log').open('w');workers.append(subprocess.Popen([af,'-u',str(r/'screen_native_polar.py'),str(i)],stdout=f,stderr=subprocess.STDOUT))
 for p in workers:assert p.wait(timeout=3600)==0
 rows=[]
 for i in [0,1]:
  p=r/f'native-polar-results-{i}.json'
  if p.exists():rows+=json.loads(p.read_text())
 (r/'native-polar-summary.json').write_text(json.dumps(rows,indent=2))
 pool=sorted([x for x in rows if x['polar_gate_pass']],key=lambda x:(x['polar_metrics']['delta_unsatisfied_Hbonds'],x['polar_metrics']['dG_REU']))
 selected=[]
 for case in sorted({x['case_id'] for x in pool}):
  selected.append(next(x for x in pool if x['case_id']==case))
 selected=selected[:3]
 (r/'selected-backbones.json').write_text(json.dumps(selected,indent=2));state('native_polar_complete',qualified=len(pool),selected=len(selected))
except SystemExit:raise
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

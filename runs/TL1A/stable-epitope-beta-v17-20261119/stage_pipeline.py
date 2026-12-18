from pathlib import Path
import subprocess,json,time,traceback
r=Path(__file__).resolve().parent;b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116');bg=str(b/'opt/boltzgen-v6-env/bin/python');af=str(b/'opt/bindcraft-env/bin/python')
def state(stage,**kw):(r/'pipeline-status.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2));print(stage,kw,flush=True)
def run(script,python,timeout):
 state(script)
 with (r/(script+'.log')).open('a') as f:subprocess.run([python,str(r/script)],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=timeout)
try:
 state('waiting_backbones');deadline=time.time()+4200
 while time.time()<deadline:
  states=[json.loads((r/('rfd3-seed'+s)/'status.json').read_text()) for s in ['1701','1702']]
  if any(s['stage']=='failed' for s in states):raise RuntimeError('Backbone generation failed; inspect per-seed logs')
  if all(s['stage']=='complete' for s in states):break
  time.sleep(15)
 else:raise TimeoutError('Backbone generation wait')
 run('screen_geometry.py',bg,600)
 if not json.loads((r/'selected-backbones.json').read_text()):
  state('needs_geometry_adaptation');raise SystemExit(0)
 run('design_sequences.py',bg,3600)
 state('monomer_screen')
 workers=[]
 for shard in [0,1]:
  f=(r/f'monomer-{shard}.log').open('a');workers.append((subprocess.Popen([af,'-u',str(r/'run_monomer.py'),str(shard)],stdout=f,stderr=subprocess.STDOUT),f))
 for proc,f in workers:
  code=proc.wait(timeout=3600);f.close();assert code==0,code
 run('aggregate_fold_screen.py',bg,300)
 state('fold_screen_complete',selected_for_complex=len(json.loads((r/'selected-complex.json').read_text())))
except BaseException as e:
 if isinstance(e,SystemExit) and e.code==0:raise
 state('failed',error=str(e),traceback=traceback.format_exc());raise

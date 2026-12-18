
from pathlib import Path
import json,time,subprocess,traceback
r=Path(__file__).resolve().parent;plan=json.loads((r/'plan.json').read_text());af=Path(plan['AF2']['path']);of=Path(plan['OF3']['path']);last=None
python='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python'
deadline=time.time()+14400
while time.time()<deadline:
 try:
  states={sid:json.loads((af/sid/'status.json').read_text()) if (af/sid/'status.json').exists() else {'stage':'pending'} for sid in plan['prediction_sequences']}
  ofs=json.loads((of/'status.json').read_text()) if (of/'status.json').exists() else {'stage':'pending'}
  n_af=sum(len(json.loads(p.read_text())) for p in af.glob('*/results.json'));n_of=sum(len(json.loads(p.read_text())['samples']) for p in of.glob('*.manifest.json'))
  state={'AF2_structures':n_af,'OF3_structures':n_of,'AF2_states':states,'OF3_state':ofs}
  (r/'progress.json').write_text(json.dumps(state,indent=2))
  if (n_af,n_of)!=last:
   for script in ['score_ipsae.py','review_structures.py']:
    with (r/(script+'.log')).open('a') as log:subprocess.run([python,str(r/script)],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=300)
   last=(n_af,n_of);print('validated structures',last,flush=True)
  if any(x['stage']=='failed' for x in states.values()) or ofs['stage']=='failed':
   print('FAILURE requires inspection',flush=True);(r/'monitor-alert.json').write_text(json.dumps(state,indent=2));break
  if n_af==6 and n_of==12 and all(x['stage']=='complete' for x in states.values()) and ofs['stage']=='complete':
   (r/'validation-complete.json').write_text(json.dumps({'AF2':6,'OF3':12,'all_jobs_complete':True}));print('VALIDATION COMPLETE',flush=True);break
 except (json.JSONDecodeError,FileNotFoundError):pass
 except Exception as e:
  (r/'monitor-error.json').write_text(json.dumps({'error':str(e),'traceback':traceback.format_exc()}));raise
 time.sleep(30)

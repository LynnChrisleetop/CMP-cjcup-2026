
import json,os,subprocess,time,traceback
from pathlib import Path
r=Path(__file__).resolve().parent
t=r.parents[1]/'TL1A'
b=r.parents[5]
py=b/'opt/bindcraft-env/bin/python'
ep=Path('/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python')
def state(stage,**kwargs):
 (r/'sibling-validation-status.json').write_text(json.dumps(dict(stage=stage,**kwargs),indent=2))
try:
 state('waiting_for_representative_panel')
 for _ in range(360):
  try: stage=json.loads((r/'validation-status.json').read_text())['stage']
  except (FileNotFoundError,json.JSONDecodeError):stage='pending'
  if stage=='prediction_complete':break
  if stage in ['failed','prediction_failed','complete_no_fold_pass']:raise RuntimeError(stage)
  time.sleep(10)
 else:raise TimeoutError('representative panel')
 rows=json.loads((r/'fold-summary.json').read_text())
 previous=json.loads((r/'validation-selection.json').read_text())
 done={x['id'] for x in previous}
 chosen=[x for x in rows if x['fold_pass'] and x['id'] not in done]
 assert len(chosen)==2
 (r/'validation-selection.json').write_text(json.dumps(previous+chosen,indent=2))
 a,o,e=(r/x for x in ['af2-complex','of3-complex','esmfold2-complex'])
 seqs={x['id']:x['sequence'] for x in chosen}
 for d in [a,e/'inputs']:(d/'sequences.json').write_text(json.dumps({x['id']:x['sequence'] for x in previous+chosen},indent=2))
 (o/'selection.json').write_text(json.dumps(previous+chosen))
 target=(r/'official-target.fasta').read_text().splitlines()[1]
 base=json.loads((t/'of3-polar-beta-v20-20261120/v20_p74N.json').read_text())
 for sid,seq in seqs.items():
  doc={**base,'name':'IL7RA_'+sid,'chains':[dict(base['chains'][0],sequence=target,msa_file=str(o/'target.a3m')),dict(base['chains'][-1],sequence=seq)]}
  (o/(sid+'.json')).write_text(json.dumps(doc,indent=2))
 old=t/'esmfold2-calibration-20261120'
 jobs={}
 for name,cmd,env in [
  ('AF2',[str(py),'-u',str(a/'worker.py'),'0',*seqs],os.environ.copy()),
  ('OF3',['python3','-u',str(o/'run_of3.py')],os.environ.copy()),
  ('ESMFold2',[str(ep),'-u',str(e/'predict.py'),str(old/'weights-xet'),*seqs],dict(os.environ,ESM_STATUS_FILE='siblings-status.json',CUDA_VISIBLE_DEVICES='1',PYTHONPATH=str(old/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4'))]:
  lg=(r/(name+'-siblings.log')).open('w')
  jobs[name]=subprocess.Popen(cmd,cwd=r,env=env,stdout=lg,stderr=subprocess.STDOUT)
 state('complex_running',chosen=list(seqs),workers={k:v.pid for k,v in jobs.items()})
 rc={k:v.wait() for k,v in jobs.items()}
 state('prediction_complete' if not any(rc.values()) else 'prediction_failed',return_codes=rc,chosen=list(seqs))
except Exception as exc:
 state('failed',error=str(exc),traceback=traceback.format_exc());raise

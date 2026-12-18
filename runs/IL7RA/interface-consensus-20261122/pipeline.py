
import json,os,subprocess,time,traceback
from pathlib import Path
r=Path(__file__).resolve().parent
t=r.parents[1]/'TL1A'
b=r.parents[5]
py=b/'opt/bindcraft-env/bin/python'
ep=Path('/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python')
def state(stage,**kwargs):
 (r/'validation-status.json').write_text(json.dumps(dict(stage=stage,**kwargs),indent=2))
try:
 state('waiting_for_fold')
 for _ in range(360):
  try: statuses=[json.loads((r/'fold-screen'/f'status-{i}.json').read_text()) for i in [0,1]]
  except (FileNotFoundError,json.JSONDecodeError):statuses=[]
  if any(x['stage']=='failed' for x in statuses):raise RuntimeError(str(statuses))
  if len(statuses)==2 and all(x['stage']=='complete' for x in statuses):break
  time.sleep(10)
 else:raise TimeoutError('fold timeout')
 items=json.loads((r/'fold-screen-selection.json').read_text())
 f=sum([json.loads((r/'fold-screen'/f'results-{i}.json').read_text()) for i in [0,1]],[])
 assert len(f)==2*len(items)
 rows=[]
 for x in items:
  rr=[y for y in f if y['id']==x['id']]
  assert len(rr)==2
  pl=min(y['pLDDT'] for y in rr)
  rms=max(y['CA_RMSD_to_design_A'] for y in rr)
  rows.append(dict(x,min_plddt=pl,max_RMSD_A=rms,fold_pass=pl>=80 and rms<=2.5))
 rows.sort(key=lambda x:(not x['fold_pass'],not x['local_pass'],x['delta_unsat'],x['delta_dG_REU'],-x['min_plddt']))
 (r/'fold-summary.json').write_text(json.dumps(rows,indent=2))
 chosen=[]
 for x in rows:
  if not x['fold_pass'] or x['id']=='parent_1_1':continue
  if any(x['arm']==y['arm'] for y in chosen):continue
  chosen.append(dict(x,complex_design=x['backbone']))
  if len(chosen)==2:break
 (r/'validation-selection.json').write_text(json.dumps(chosen,indent=2))
 if not chosen:state('complete_no_fold_pass');raise SystemExit(0)
 a,o,e=(r/x for x in ['af2-complex','of3-complex','esmfold2-complex'])
 seqs={x['id']:x['sequence'] for x in chosen}
 for d in [a,e/'inputs']:(d/'sequences.json').write_text(json.dumps(seqs,indent=2))
 (o/'selection.json').write_text(json.dumps(chosen))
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
  ('ESMFold2',[str(ep),'-u',str(e/'predict.py'),str(old/'weights-xet'),*seqs],dict(os.environ,CUDA_VISIBLE_DEVICES='1',PYTHONPATH=str(old/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4'))]:
  lg=(r/(name+'.log')).open('w')
  jobs[name]=subprocess.Popen(cmd,cwd=r,env=env,stdout=lg,stderr=subprocess.STDOUT)
 state('complex_running',chosen=list(seqs),workers={k:v.pid for k,v in jobs.items()})
 rc={k:v.wait() for k,v in jobs.items()}
 state('prediction_complete' if not any(rc.values()) else 'prediction_failed',return_codes=rc,chosen=list(seqs))
except Exception as exc:
 state('failed',error=str(exc),traceback=traceback.format_exc());raise

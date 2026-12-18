import fcntl
import csv,json,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
p=r.parents[1]
def rd(f):return json.loads(f.read_text())
def h(s):return hashlib.sha256(s.encode()).hexdigest()
def save(path,key,items):
 with path.open(newline='') as f:
  x=csv.DictReader(f,delimiter='\t');rows={u[key]:u for u in x};fields=x.fieldnames
 for u in items:rows[u[key]]=u
 t=path.with_suffix('.tmp')
 with t.open('w',newline='') as f:
  w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows.values())
 t.replace(path)
cs=[];ev=[];results=[];seen=set()
for d in (r/'shifted_helices',):
 g=d/'generated.json'
 if not g.exists():continue
 a=rd(g)
 peer={v['id']:v for v in rd(d/'selected.json')} if (d/'selected.json').exists() else {}
 diversity=rd(d/'diversity.json') if (d/'diversity.json').exists() else {}
 folds=rd(d/'ESM/fold-only/results.json') if (d/'ESM/fold-only/results.json').exists() else {}
 ranking={v['id']:v for v in rd(d/'decisions.json')} if (d/'decisions.json').exists() else {}
 for x in sorted(a,key=lambda x:(x['id'] not in peer,not x['geometry_pass'],x['id'])):
  sid=x['id'];seq=x['sequence'];key=h(seq)
  duplicate=key in seen;seen.add(key)
  final=ranking.get(sid,{})
  accepted=final.get('passed') and all(z['clear'] for z in final['N133'])
  reason='exact duplicate in this panel' if duplicate else ('initial geometry or sequence screen' if not x['geometry_pass'] else '')
  if not diversity.get(x['backbone'],{}).get('distinct',True) and not duplicate:
   reason='continuous scaffold is within 2 A CA RMSD of the R60K parent family'
  if sid in folds and not folds[sid]['passed'] and not reason:reason='monomer fold confidence or design recovery below screening threshold'
  if final and not accepted and not reason:
   if final.get('seed46',0)<.50:reason='seed46 below internal ipSAE10 first-pass gate'
   elif 'seed47' in final:reason='confirmation structure, score, or glycan gate failed'
   else:reason='first-pass interface geometry gate failed'
  cs.append(dict(candidate_id=sid,target_id='TL1A',molecule_type='minibinder',sequence=seq,length_aa=len(seq),sequence_sha256=key,first_generated_at='2026-11-22',origin_run_id=r.name,parent_candidate_id='NA',target_manifest_sha256='NA',generation_method=f'BoltzGen {d.name} conditioned on consensus motif',generation_config_sha256=h((d/'design.yaml').read_text()),status='shortlisted' if accepted else 'rejected' if reason else 'generated',rejection_reason=reason))
  for seed in (46,47,50):
   f=d/'ESM'/f'seed{seed}'/sid/'result.json'
   if not f.exists():continue
   x=rd(f);assert x['seed']==seed and x['id']==sid and x['msa_sha256']=='5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0'
   results.append(dict(id=sid,seed=seed,ipSAE10=x['ipSAE']['10']))
   ev.append(dict(evaluation_id=f'{r.name}:{sid}:{seed}',candidate_id=sid,sequence_sha256=key,target_id='TL1A',target_manifest_sha256='NA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=h((r/'protocol.json').read_text()),seed=seed,status='ok',started_at='NA',finished_at='NA',summary_path=str(f.relative_to(p)),notes='full 180 aa trimer and 1024-row target MSA, default'))
with (p/'registry/.candidate-evaluation-write.lock').open('a') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 if cs:save(p/'registry/candidates.tsv','candidate_id',cs)
 if ev:save(p/'registry/evaluations.tsv','evaluation_id',ev)
(r/'scores.json').write_text(json.dumps(results,indent=2))
print(len(cs),len(ev))

import csv,json,hashlib,sys,time
from pathlib import Path
r=Path(__file__).resolve().parent
p=r.parents[1]
def rd(x):return json.loads(x.read_text())
def h(s):return hashlib.sha256(s.encode()).hexdigest()
def save(path,key,items):
 with path.open(newline='') as f:
  z=csv.DictReader(f,delimiter='\t');rows={x[key]:x for x in z};cols=z.fieldnames
 for x in items:rows[x[key]]=x
 tmp=path.with_suffix('.tmp')
 with tmp.open('w',newline='') as f:
  w=csv.DictWriter(f,cols,delimiter='\t');w.writeheader();w.writerows(rows.values())
 tmp.replace(path)
candidates=[];evaluations=[];results=[]
for track in ('TL1A','IL7RA'):
 d=r/track
 if track=='TL1A':
  source={'alt80_L78N':dict(id='alt80_L78N',sequence=rd(d/'inputs/sequences.json')['alt80_L78N'],prelim_pass=True)}
 else:
  a=d/'geometry.json'
  source={x['id']:x for x in rd(a)} if a.exists() else {}
 seen=set()
 keep={v['id'] for v in rd(d/'selected.json')} if track=='IL7RA' and (d/'selected.json').exists() else set()
 for sid,x in sorted(source.items(),key=lambda v:(v[0] not in keep,not v[1]['prelim_pass'],v[0])):
  seq=x['sequence'];assert 40<=len(seq)<=100 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
  if seq in seen and track=='IL7RA':
   x=dict(x,prelim_pass=False,duplicate=True)
  seen.add(seq)
  old='alt80_design_3_0' if track=='TL1A' else 'NA'
  if track=='IL7RA':candidates.append(dict(candidate_id=sid,target_id=track,molecule_type='minibinder',sequence=seq,length_aa=len(seq),sequence_sha256=h(seq),first_generated_at='2026-11-22',origin_run_id=r.name,parent_candidate_id=old,target_manifest_sha256='NA',generation_method='single-site alt80 variant' if track=='TL1A' else 'BoltzGen independent backbone',generation_config_sha256='NA',status='shortlisted' if track=='IL7RA' and (d/'SHORTLIST.md').exists() and sid in ('il7_exp_design_0_1','il7_exp_design_2_1') else ('generated' if x['prelim_pass'] else 'rejected'),rejection_reason='' if x['prelim_pass'] else ('exact sequence duplicate within this batch' if x.get('duplicate') else 'sequence or cross-chain geometry first screen failed')))
  q=d if track=='TL1A' else d/'fold'/sid
  for seed in (46,47):
   f=q/f'seed{seed}'/sid/'result.json'
   if not f.exists():continue
   v=rd(f);assert v['id']==sid and v['seed']==seed and v['msa_sha256']==h((q/'inputs/target.a3m').read_text())
   results.append(dict(track=track,id=sid,seed=seed,ipSAE10=v['ipSAE']['10']))
   evaluations.append(dict(evaluation_id=f'{r.name}:{sid}:{seed}',candidate_id=sid,sequence_sha256=h(seq),target_id=track,target_manifest_sha256='NA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=h((r/'protocol.json').read_text()),seed=seed,status='ok',started_at='NA',finished_at='NA',summary_path=str(f.relative_to(p)),notes='default mask, full target, standard MSA'))
tl=r/'TL1A/decisions.json'
if tl.exists():
    added={x['id'] for x in rd(tl) if x['added_to_draft']}
    with (p/'registry/candidates.tsv').open(newline='') as f:
        ranked=[dict(x,status='shortlisted') for x in csv.DictReader(f,delimiter='\t') if x['candidate_id'] in added]
    candidates.extend(ranked)
save(p/'registry/candidates.tsv','candidate_id',candidates)
save(p/'registry/evaluations.tsv','evaluation_id',evaluations)
(r/'scores.json').write_text(json.dumps(results,indent=2))
print(len(candidates),len(evaluations))

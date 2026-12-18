import csv,json,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
p=r.parents[1]
def read(f):return json.loads(f.read_text())
def hash(s):return hashlib.sha256(s.encode()).hexdigest()
def update(f,key,records):
 with f.open(newline='') as a:
  z=csv.DictReader(a,delimiter='\t');rows={q[key]:q for q in z};fields=z.fieldnames
 for q in records:rows[q[key]]=q
 temp=f.with_suffix('.tmp')
 with temp.open('w',newline='') as a:
  w=csv.DictWriter(a,fields,delimiter='\t');w.writeheader();w.writerows(rows.values())
 temp.replace(f)
cr=[];er=[]
for track in ('TL1A','IL7RA'):
 q=r/track
 if track=='TL1A':
  panel=read(q/'inputs/sequences.json');d=q;parent='alt80_design_3_0';method='single-site and double-site variants'
 else:
  f=q/'generated.json'
  if not f.exists():continue
  panel={x['id']:x['sequence'] for x in read(f)};d=q/'esm';parent='NA';method='BoltzGen independent generation'
 for sid,s in panel.items():
  cr.append(dict(candidate_id=sid,target_id=track,molecule_type='minibinder',sequence=s,length_aa=len(s),sequence_sha256=hash(s),first_generated_at='2026-11-22',origin_run_id=r.name,parent_candidate_id=parent,target_manifest_sha256='NA',generation_method=method,generation_config_sha256='NA',status='generated'))
  for seed in (46,47):
   f=d/f'seed{seed}'/sid/'result.json'
   if not f.exists():continue
   m=read(f);assert m['id']==sid and m['seed']==seed and m['msa_sha256']==hash((d/'inputs/target.a3m').read_text())
   er.append(dict(evaluation_id=f'{r.name}:{sid}:{seed}',candidate_id=sid,sequence_sha256=hash(s),target_id=track,target_manifest_sha256='NA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=hash((r/'protocol.json').read_text()),seed=seed,status='ok',started_at='NA',finished_at='NA',summary_path=str(f.relative_to(p)),notes='same default protocol and historical seed-matched control'))
update(p/'registry/candidates.tsv','candidate_id',cr)
update(p/'registry/evaluations.tsv','evaluation_id',er)
print(len(cr),len(er))

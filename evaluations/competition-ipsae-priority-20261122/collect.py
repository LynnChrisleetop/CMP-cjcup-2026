import csv,json,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
p=r.parents[1]
def read(f):return json.loads(f.read_text())
def h(s):return hashlib.sha256(s.encode()).hexdigest()
def update(dest,key,items):
 with dest.open(newline='') as f:
  z=csv.DictReader(f,delimiter='\t');fields=z.fieldnames;rows={x[key]:x for x in z}
 for x in items:rows[x[key]]=x
 tmp=dest.with_suffix('.tmp')
 with tmp.open('w',newline='') as f:
  w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows.values())
 tmp.replace(dest)
known_r={}
with (p/'registry/candidates.tsv').open(newline='') as f:
 for x in csv.DictReader(f,delimiter='\t'):known_r[x['candidate_id']]=x
scores=[];cs=[];es=[]
tl=r/'TL1A'
proposal=tl/'proposals.json'
if proposal.exists():
 for x in read(proposal)['proposals']:
  sid=x['id'];seq=x['sequence']
  cs.append(dict(candidate_id=sid,target_id='TL1A',molecule_type='minibinder',sequence=seq,length_aa=80,sequence_sha256=h(seq),first_generated_at='2026-11-22',origin_run_id=r.name,parent_candidate_id='alt80_R60K_L78N',target_manifest_sha256='NA',generation_method='SolubleMPNN fixed backbone',generation_config_sha256='NA',status='generated'))
for f in sorted(r.glob('**/result.json')):
 x=read(f);sid=x['id'];seed=x['seed'];track=f.relative_to(r).parts[0]
 inputs=f.parents[2]/'inputs'
 seq=read(inputs/'sequences.json')[sid]
 assert x['msa_sha256']==h((inputs/'target.a3m').read_text())
 assert len(seq)==(int(known_r[sid]['length_aa']) if sid in known_r else 80)
 scores.append(dict(id=sid,track=track,seed=seed,ipSAE10=x['ipSAE']['10'],binder_MSA=x['binder_msa']))
 es.append(dict(evaluation_id=f'{r.name}:{sid}:{seed}',candidate_id=sid,target_id=track,sequence_sha256=h(seq),target_manifest_sha256='NA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=h((r/'protocol.json').read_text()),seed=seed,status='ok',started_at='NA',finished_at='NA',summary_path=str(f.relative_to(p)),notes='standard target MSA, default'))
update(p/'registry/candidates.tsv','candidate_id',cs)
if es:update(p/'registry/evaluations.tsv','evaluation_id',es)
(r/'scores.json').write_text(json.dumps(scores,indent=2))
print(scores)

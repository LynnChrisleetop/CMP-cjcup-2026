from pathlib import Path
import csv,json,re,shutil,subprocess,os
p=Path.cwd();w=p/'evaluations/two-track-surface-expansion-20261125'
e=p/'evaluations';refs={'TL1A':e/'tl1a-prospective-20261123','IL7RA':e/'il7ra-holdout-20261125'}
seen={r['sequence'] for r in csv.DictReader((p/'registry/candidates.tsv').open(),delimiter='\t')}
for f in (e/'two-track-surface-followup-20261125').glob('*/refold/inputs/sequences.json'):
 seen.update(json.loads(f.read_text()).values())
plans={}
for target,ref in refs.items():
 d=w/target;meta=json.loads((d/'plan.json').read_text());sites=set(meta['mutable_sites'])
 lines=(d/'out/seqs/parent.fa').read_text().splitlines()
 parent=lines[1].split('/')[-1];valid={}
 def hydro(s):return sum(s[i-1] in 'AVILMFWY' for i in sites)
 for hdr,s in zip(lines[2::2],lines[3::2]):
  s=s.split('/')[-1];m=re.search(r'(?<!global_)score=([0-9.]+)',hdr)
  if not m or s in seen or len(s)!=len(parent) or 'C' in s or re.search('N[^P][ST]',s):continue
  diff={i for i,(a,b) in enumerate(zip(parent,s),1) if a!=b}
  assert diff<=sites
  if not diff or hydro(s)>=hydro(parent):continue
  valid[s]=min(valid.get(s,100),float(m[1]))
 picks=sorted(valid,key=lambda s:(hydro(s),valid[s],s))[:6 if target=='TL1A' else 4]
 dst=d/'refold';dst.mkdir(exist_ok=True)
 shutil.copytree(ref/'inputs',dst/'inputs',dirs_exist_ok=True)
 shutil.copy2(ref/'predict.py',dst/'predict.py')
 candidates={meta['parent']:parent}
 for j,s in enumerate(picks,1):candidates[f'{target.lower()}_surface_expansion_{j}']=s
 if picks:(dst/'inputs/sequences.json').write_text(json.dumps(candidates,indent=2))
 plans[target]=dict(parent=meta['parent'],selected=len(picks),eligible_pool=len(valid),panel=list(candidates))
(w/'candidate-panel.json').write_text(json.dumps(plans,indent=2));print(plans)

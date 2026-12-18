from pathlib import Path
import json,subprocess,os
b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
p=b/'personal/DPcompetition/changjiang-cup-2026'
e=p/'evaluations'
q=e/'tl1a-independent-alternate-helices-20261123'
d=q/'alternate_helices'

import csv,numpy as np,hashlib
out=e/'competition-ipsae-min-audit-20261123';out.mkdir(exist_ok=True)
def rd(f):return json.loads(f.read_text())
def table(f):return list(csv.DictReader(f.open(),delimiter='\t'))
def save(name,rows):
 with (out/name).open('w',newline='') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for x in rows for k in x)),delimiter='\t');w.writeheader();w.writerows(rows)
def directed(m):
 mask=m<10;n=mask.sum(axis=1);d=np.maximum(1,1.24*np.cbrt(np.maximum(n,19)-15)-1.8)
 return float(((mask/(1+(m/d[:,None])**2)).sum(axis=1)/np.maximum(1,n)).max())
ev=table(p/'registry/evaluations.tsv')
rows=[];missing=[]
for x in ev:
 t=x['target_id']
 if t not in ('TL1A','IL7RA') or x['evaluator_name']!='ESMFold2' or x['status']!='ok':continue
 f=p/x['summary_path'];o=rd(f)
 chains='ABC' if t=='TL1A' else 'A';n=180 if t=='TL1A' else 219
 raw=f.with_name('model_10_10.txt')
 a={}
 if raw.exists():
  for line in raw.read_text().splitlines():
   z=line.split()
   if len(z)>6 and z[4]=='asym' and 'D' in z[:2]:a[tuple(z[:2])]=float(z[5])
 npz=f.with_name('confidence-native.npz')
 if npz.exists():m=np.load(npz)['pae_angstrom']
 elif f.with_name('confidence.json').exists():m=np.asarray(rd(f.with_name('confidence.json'))['pae'])
 else:m=None
 try:
  pairs=[]
  for i,c in enumerate(chains):
   for k,block in [((c,'D'),None if m is None else m[i*n:(i+1)*n,n*len(chains):]),(('D',c),None if m is None else m[n*len(chains):,i*n:(i+1)*n])]:
    if block is not None:
     q=directed(block)
     if k in a:assert abs(a[k]-q)<2e-6,(a[k],q)
     else:a[k]=q
   pairs.append(min(a[c,'D'],a['D',c]))
  d={f'{i}_to_{j}':v for (i,j),v in a.items()}
  d.update({f'{c}_pair_min':v for c,v in zip(chains,pairs)})
  merged=min(directed(m[:3*n,3*n:]),directed(m[3*n:,:3*n])) if t=='TL1A' and m is not None else None
  old=max(a.values());assert abs(old-float(o['ipSAE']['10']))<2e-6
  rows.append(dict(target=t,id=x['candidate_id'],seed=int(o['seed']),gpu=o.get('gpu'),msa=o.get('msa_sha256'),old=old,pair_min_best=max(pairs),pair_min_worst=min(pairs),merged_min=merged,**d,source=x['summary_path']))
 except (KeyError,AssertionError,ValueError) as exc:missing.append(dict(source=x['summary_path'],error=str(exc)))
save('all-evaluations.tsv',rows)
(out/'archive-exceptions.json').write_text(json.dumps(missing,indent=2))
for t,version in [('TL1A','20261122_v04'),('IL7RA','20261122_v03')]:
 draft=p/'submissions'/t/version
 names={x['name'] for x in table(draft/'candidate_mapping.tsv')}
 subset={}
 for x in rows:
  if x['target']==t and x['seed']==46:subset.setdefault(x['id'],x.copy())
 rank=list(subset.values())
 for k in ['old','pair_min_best','pair_min_worst','merged_min']:
  a=sorted((x for x in rank if x[k] is not None),key=lambda x:-x[k])
  for i,x in enumerate(a,1):x['rank_'+k]=i if i==1 or x[k]!=a[i-2][k] else a[i-2]['rank_'+k]
 for x in rank:x.update(in_draft=x['id'] in names,rank_change=x['rank_old']-x['rank_pair_min_best'])
 rank.sort(key=lambda x:x['rank_pair_min_best'])
 save(t+'-seed46.tsv',rank)
 print(t,len(rank),'missing draft',names-set(subset),'top',[(x['id'],round(x['pair_min_best'],3),x['rank_change']) for x in rank[:6]],'draft',[(x['id'],x['rank_old'],x['rank_pair_min_best']) for x in rank if x['in_draft']],'jumps',[(x['id'],x['rank_change']) for x in sorted(rank,key=lambda x:-abs(x['rank_change']))[:5]])
 subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=draft,check=True)
print('exceptions',len(missing),missing[:3])

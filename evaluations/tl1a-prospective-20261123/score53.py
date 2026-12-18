import json,csv,numpy as np
from pathlib import Path
def score(m):
 valid=m<10
 n=valid.sum(1)
 d=np.maximum(1,1.24*np.cbrt(np.maximum(n,19)-15)-1.8)
 return float(((valid/(1+(m/d[:,None])**2)).sum(1)/np.maximum(n,1)).max())
rows=[]
for f in sorted(Path('seed53').glob('*/confidence-native.npz')):
 m=np.load(f)['pae_angstrom']
 out={'candidate':f.parent.name,'seed':53}
 pairs=[]
 for i,c in enumerate('ABC'):
  sl=slice(180*i,180*(i+1))
  a,b=score(m[sl,540:]),score(m[540:,sl])
  out.update({c+'_to_D':a,'D_to_'+c:b})
  pairs.append(min(a,b))
 out.update(best_pair_min=max(pairs),worst_pair_min=min(pairs),merged_target_min=min(score(m[:540,540:]),score(m[540:,:540])))
 rows.append(out)
assert len(rows)==4
with Path('seed53-ranking.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(sorted(rows,key=lambda x:-x['best_pair_min']))

from pathlib import Path
import json,itertools,numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;p=r.parents[1]
controls=[]
for sid,folder in [('alt80_design_3_0','competition-panel-20261122'),('alt80_R60K','competition-expansion-20261122')]:
 for seed in (46,47):
  d=p/'evaluations'/folder/'TL1A'/f'seed{seed}'/sid
  controls.append((sid,seed,d))
parser=PDBParser(QUIET=True)
mods=[parser.get_structure(str(j),v[2]/'model.pdb')[0] for j,v in enumerate(controls)]
ref=mods[-1];ids='ABC'
def ca(m,k):return np.array([z['CA'].coord for z in m[k]])
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((x-a).T@(y-b));d=np.eye(3);d[2,2]=np.linalg.det(u@v);rot=u@d@v;return rot,b-a@rot
sets=[]
for m in mods:
 opts=[]
 x=np.concatenate([ca(m,k) for k in ids])
 for perm in itertools.permutations(ids):
  y=np.concatenate([ca(ref,k) for k in perm]);a,b=fit(x,y)
  z=np.argsort(np.linalg.norm(x@a+b-y,axis=1))[:432];a,b=fit(x[z],y[z])
  tar=float(np.linalg.norm(x[z]@a+b-y[z],axis=1).mean())
  bind=float(np.linalg.norm(ca(m,'D')@a+b-ca(ref,'D'),axis=1).mean())
  opts.append((tar,bind,perm))
 best=min(v[0] for v in opts)
 _,_,perm=min((v for v in opts if v[0]<best+.25),key=lambda v:v[1])
 def atoms(c,start):return [(j,a.coord) for j,z in enumerate(c,start) for a in z if a.element not in ('H','D')]
 ba=atoms(m['D'],1);pairs=set()
 for k,ref_id in zip(ids,perm):
  ta=atoms(m[k],72);x=cdist([a[1] for a in ta],[a[1] for a in ba])
  pairs.update((ref_id,ta[u][0],ba[v][0]) for u,v in zip(*np.where(x<=5)))
 sets.append(pairs)
shared=set.intersection(*sets)
from collections import Counter
counts=Counter(k[2] for k in shared)
assert len(shared)>=8
import shutil
shutil.copy2(controls[-1][2]/'model.pdb',r/'reference.pdb')
(r/'anchor-consensus.json').write_text(json.dumps(dict(controls=[{'id':n,'seed':s,'path':str(d)} for n,s,d in controls],common_contact_pairs=sorted(shared),common_binder_contact_counts=counts),indent=2))
print('consensus',len(shared),'anchor residues',sorted(counts.items()))


import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser,MMCIFParser
r=Path(__file__).resolve().parent
p=r.parents[2]
raw=next((p/'targets/IL7RA/raw').rglob('3DI3.cif'))
m=MMCIFParser(QUIET=True).get_structure('raw',raw)[0]
rad={'O':1.52,'N':1.55,'C':1.70,'S':1.80}
def atoms(res):
 return [a for z in res for a in z if a.element in rad]
def coords(a):return np.array([x.coord for x in a])
def radii(a):return np.array([rad[x.element] for x in a])
def frame(res):
 cg,o,n=[res[k].coord.astype(float) for k in ('CG','OD1','ND2')]
 a=cg-n;a/=np.linalg.norm(a)
 b=o-n;b-=a*(a@b);b/=np.linalg.norm(b)
 return n,np.stack([a,b,np.cross(a,b)],axis=1)
lib=[]
for name,i in [('E',49),('D',65),('C',151)]:
 n,q=frame(m['B'][i-20]);a=atoms([z for z in m[name] if z.resname=='NAG'])
 assert len(a)>=20
 lib.append((i,a,(coords(a)-n)@q))
rows=[]
for seed in [42,43,44,45]:
 d=r.parent/'pilot-20261121/esmfold2-complex/predictions/design_1_1' if seed==42 else r/f'seed{seed}'/'design_1_1'
 if not (d/'result.json').exists():continue
 st=PDBParser(QUIET=True).get_structure(str(seed),d/'model.pdb')[0];t,b=list(st)
 stsite=list(t)[182-21]
 assert stsite.resname=='ASN'
 n,q=frame(stsite)
 target=atoms(z for z in t if z is not stsite);binder=atoms(b)
 for name,aa,xyz in lib:
  for angle in [-30,-15,0,15,30]:
   a=np.deg2rad(angle);s,c=np.sin(a),np.cos(a)
   rot=np.array([[1,0,0],[0,c,-s],[0,s,c]])
   x=xyz@rot@q.T+n
   def calc(group):
    ds=cdist(x,coords(group))
    ov=radii(aa)[:,None]+radii(group)[None,:]-ds
    return float(ds.min()),int((ov>.60).sum())
   td,tc=calc(target);bd,bc=calc(binder)
   rows.append(dict(seed=seed,template_NAG2_from_3DI3_site=name,angle_deg=angle,site=182,min_binder_A=bd,binder_overlaps=bc,target_overlaps=tc))
(r/'N182-proxy.json').write_text(json.dumps(rows,indent=2))
for seed in sorted({x['seed'] for x in rows}):
 cand=[x for x in rows if x['seed']==seed and x['target_overlaps']==0]
 print(seed,len(cand),sum(x['binder_overlaps']==0 for x in cand),min((x['min_binder_A'] for x in cand),default=None))


from pathlib import Path
import json,itertools
import numpy as np
r=Path(__file__).resolve().parent
sources=json.loads((r.parent/'diversity-v13-20261118/ipsae/source-index.json').read_text())
def ca(path):
 out={}
 for line in path.read_text().splitlines():
  if line.startswith('ATOM') and line[12:16].strip()=='CA':
   out.setdefault(line[21],[]).append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
 return {k:np.array(v) for k,v in out.items()}
def fit(x,y):
 xc=x.mean(0);yc=y.mean(0);u,s,vt=np.linalg.svd((x-xc).T@(y-yc));d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);rot=u@d@vt
 return rot,yc-xc@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
out=[]
for f in (r/'ipsae-new').glob('*/*/model.pdb'):
 engine=f.parents[1].name;sid=f.parent.name
 x=ca(f);xb=[k for k,v in x.items() if len(v)==80];xt=[k for k,v in x.items() if len(v)==180]
 if len(xb)!=1 or len(xt)!=3:continue
 for ref in sources:
  if ref['id']!=sid:continue
  y=ca(Path(ref['folder'])/'model.pdb');yb=ref['binder'];yt=[k for k,v in y.items() if len(v)==180]
  if len(yt)!=3:continue
  pairs=[]
  for perm in itertools.permutations(yt):
   xx=np.concatenate([x[k][16:] for k in xt]);yy=np.concatenate([y[k][16:] for k in perm])
   rot,t=fit(xx,yy);pairs.append((rms(xx@rot+t,yy),rms(x[xb[0]]@rot+t,y[yb])))
  best=min(a for a,b in pairs);pose=min(b for a,b in pairs if a<=best+0.25)
  rot,t=fit(x[xb[0]],y[yb])
  out.append({'engine':engine,'id':sid,'reference_engine':ref['engine'],'replicate':ref['replicate'],'target_core_CA_RMSD':best,'binder_pose_CA_RMSD_symmetry_aware':pose,'binder_fold_CA_RMSD':rms(x[xb[0]]@rot+t,y[yb]),'alignment':'target positions 17-180; permutations within 0.25 A of best target RMSD'})
(r/'new-engine-pose-comparison.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))

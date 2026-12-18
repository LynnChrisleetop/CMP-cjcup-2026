from pathlib import Path
import json,itertools,sys,subprocess
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
p=r.parents[2]
t=p/'runs/TL1A'
parser=PDBParser(QUIET=True)
root=t/'af2-beta-v15-20261119/alt80_design_3_0'
var=r/'af2/alt80_R60K_L78N'
scorer=r/'inputs/ipsae-pinned.py'
def ca(f):
 m=parser.get_structure('x',f)[0]
 v=[np.array([z['CA'].coord for z in c]) for c in m];assert list(map(len,v))==[180,180,180,80]
 return v,list(m)[-1].id
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((x-a).T@(y-b));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v;return rot,b-a@rot
def pose(a,b):
 x=np.concatenate(a[:3]);v=[]
 for perm in itertools.permutations(range(3)):
  y=np.concatenate([b[k] for k in perm]);g,t=fit(x,y);ix=np.argsort(np.linalg.norm(x@g+t-y,axis=1))[:432];g,t=fit(x[ix],y[ix])
  v.append((float(np.mean(np.linalg.norm(x[ix]@g+t-y[ix],axis=1))),float(np.sqrt(np.mean(np.sum((a[-1]@g+t-b[-1])**2,axis=1))))))
 low=min(item[0] for item in v)
 return min(item[1] for item in v if item[0]<=low+.25)
out=r/'af2-audit';out.mkdir(exist_ok=True)
def ip(path,model,role):
 f=path/(model+'.pdb')
 xyz,binder=ca(f)
 d=out/(model+'-'+role);d.mkdir(exist_ok=True)
 m=d/'model.pdb';m.write_bytes(f.read_bytes())
 conf=d/'confidence.json'
 with np.load(path/(model+'.npz')) as z:conf.write_text(json.dumps(dict(pae=z['pae_angstrom'].tolist())))
 subprocess.run([sys.executable,str(scorer),str(conf),str(m),'10','10'],stdout=subprocess.DEVNULL,check=True)
 v=[x.split() for x in (d/'model_10_10.txt').read_text().splitlines()]
 return max(float(x[5]) for x in v if len(x)>6 and x[4]=='max' and binder in x[:2]),xyz
data=[]
for model in ('model_1','model_3'):
 if not (var/(model+'.npz')).exists():continue
 x,a=ip(root,model,'parent');y,b=ip(var,model,'variant')
 data.append(dict(model=model,parent_ipSAE10=x,variant_ipSAE10=y,pose_A=pose(b,a)))
(out/'summary.json').write_text(json.dumps(data,indent=2));print(data)

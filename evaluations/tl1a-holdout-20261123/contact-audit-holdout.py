__file__='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-alternate-helix-surface-20261123/screen.py'
import json,os,re,sys,time,subprocess,itertools
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser,PDBParser,PDBIO
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;p=r.parents[1]
d=r/sys.argv[1];e=d/'ESM';arm=json.loads((d/'arm.json').read_text())
def rd(f):return json.loads(f.read_text())
def state(s,**k):
 t=d/'screen-status.tmp';t.write_text(json.dumps(dict(stage=s,**k),indent=2));t.replace(d/'screen-status.json')
parser=PDBParser(QUIET=True);cif=MMCIFParser(QUIET=True)
ref=parser.get_structure('ref',r/'reference.pdb')[0]
motif=np.array(arm['motif'])-1
common={tuple(x) for x in rd(r/'anchor-consensus.json')['common_contact_pairs'] if x[2]-1 in motif}
def heavy(c):return [(j,a.coord) for j,z in enumerate(c,1) for a in z if a.element not in ('H','D')]
def ca(c):return np.array([z['CA'].coord for z in c])
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((x-a).T@(y-b));d=np.eye(3);d[2,2]=np.linalg.det(u@v);rot=u@d@v;return rot,b-a@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
def compare(t,b,tref,bref,indices):
 x=np.concatenate([ca(c) for c in t]);opts=[]
 for order in itertools.permutations(range(3)):
  y=np.concatenate([ca(tref[j]) for j in order]);a,k=fit(x,y)
  ix=np.argsort(np.linalg.norm(x@a+k-y,axis=1))[:int(len(x)*.8)];a,k=fit(x[ix],y[ix])
  opts.append((rms(x[ix]@a+k,y[ix]),rms(ca(b)[indices]@a+k,ca(bref)[indices]),order,a,k))
 low=min(z[0] for z in opts)
 return min((z for z in opts if z[0]<=low+.25),key=lambda z:z[1])
def pairs(t,b,perm,backbone_only=False):
 a=([(j,a.coord) for j,z in enumerate(b,1) for a in z if a.name in ('N','CA','C','O')] if backbone_only else heavy(b));out=set();clashes=0
 for j,c in enumerate(t):
  q=heavy(c);x=cdist([k[1] for k in q],[k[1] for k in a])
  out.update(('ABC'[perm[j]],q[u][0]+71,a[v][0]) for u,v in zip(*np.where(x<=5.)))
  clashes+=int((x<1.5).sum())
 return out,clashes
def split(model):
 z=list(model);b=next(q for q in z if len(q)==80);t=[q for q in z if q is not b]
 assert len(t)==3 and all(len(x)==180 for x in t)
 return t,b
rt=[ref[c] for c in 'ABC'];rb=ref['D'];rs=''.join(seq1(z.resname) for z in rb)
parent_dir=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-alternate-helix-position28-31-20261123/contact_retained/ESM')
fixed=np.array([*range(26),*range(52,80)])
def eval_motif(f):
 obj=parser.get_structure('x',f)[0];t,b=split(obj)
 _,pose,order,rot,tr=compare(t,b,rt,rb,motif)
 con,h=pairs(t,b,order)
 return dict(anchor_RMSD_A=pose,anchor_contact_recovery=len(common&con)/len(common),hard_overlap=h,N133_ND2_min_A=float(cdist([x[1] for x in heavy(b)],[list(c)[61]['ND2'].coord for c in t]).min()))
paths=[Path(x) for x in sys.argv[2:]]
base=parser.get_structure('reference',paths[0]/'model.pdb')[0]
rt,rb=split(base)
values=[]
for path in paths:
 model=parser.get_structure('model',path/'model.pdb')[0]
 target,binder=split(model)
 _,_,perm,_,_=compare(target,binder,rt,rb,np.arange(80))
 contacts,_=pairs(target,binder,perm)
 pae=np.load(path/'confidence-native.npz')['pae_angstrom']
 mapped={}
 for chain,site,index in contacts:
  k=perm.index('ABC'.index(chain))*180+site-72
  j=540+index-1
  mapped[(chain,site,index)]=[float(pae[k,j]),float(pae[j,k])]
 values.append(mapped)
shared=set.intersection(*(set(x) for x in values))
out=[]
for c,t,i in sorted(shared):
 k=(c,t,i);v=[x[k] for x in values]
 out.append(dict(chain=c,target=t,binder=i,aa=seq1(list(rb)[i-1].resname),bidirectional=np.round(v,2).tolist(),worst_median=round(float(max(np.median(v,axis=0))),2)))
out.sort(key=lambda x:-x['worst_median'])
Path(sys.argv[0]).with_name('shared-contact-pae-holdout.json').write_text(json.dumps(out,indent=2))
print(len(out),out[:20])

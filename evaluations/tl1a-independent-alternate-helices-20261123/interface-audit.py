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
fixed=np.array([*range(26),*range(52,80)])
def eval_motif(f):
 obj=parser.get_structure('x',f)[0];t,b=split(obj)
 _,pose,order,rot,tr=compare(t,b,rt,rb,motif)
 con,h=pairs(t,b,order)
 return dict(anchor_RMSD_A=pose,anchor_contact_recovery=len(common&con)/len(common),hard_overlap=h,N133_ND2_min_A=float(cdist([x[1] for x in heavy(b)],[list(c)[61]['ND2'].coord for c in t]).min()))
from Bio.PDB.SASA import ShrakeRupley
sasa=ShrakeRupley(n_points=100)
reference=root=p/'evaluations/competition-expansion-20261122/TL1A/seed46/alt80_R60K'
control=parser.get_structure('control',reference/'model.pdb')[0]
ct,cb=split(control)
original,_=pairs(ct,cb,(0,1,2))
# Score mutation sites using the actual same-seed target trimer.
solo=cb.copy()
sasa.compute(solo,level='R')
target_atoms=np.array([a.coord for chain in ct for a in chain.get_atoms() if a.element not in ('H','D')])
site_table={}
for k,res in enumerate(solo,1):
 atom=np.array([a.coord for a in res if a.element not in ('H','D')])
 near=float(cdist(atom,target_atoms).min())
 site_table[k]=dict(parent=seq1(res.resname),target_heavy_min_A=near,apo_SASA_A2=res.sasa,contact_pairs=sum(x[2]==k for x in original))
scored=[]
for f in sorted((d/'ESM/seed46').glob('*/result.json')):
 fold=parser.get_structure(f.parent.name,f.with_name('model.pdb'))[0]
 td,bd=split(fold)
 _,pose,order,_,_=compare(td,bd,ct,cb,np.arange(80))
 ps,_=pairs(td,bd,order)
 changes=[]
 for i,(r1,r2) in enumerate(zip(cb,bd),1):
  if r1.resname==r2.resname:continue
  changes.append(dict(position=i,variant=seq1(r2.resname),**site_table[i],control_contacts=sorted([list(x[:2]) for x in original if x[2]==i]),variant_contacts=sorted([list(x[:2]) for x in ps if x[2]==i])))
 # Same .npz confidence axes as the pinned evaluator.
 data=np.load(f.with_name('confidence-native.npz'))
 pae=data['pae_angstrom']
 contacts_ref=np.argwhere(cdist(np.concatenate([ca(a) for a in td]),ca(bd))<=10)
 values=[float(pae[i,540+j]) for i,j in contacts_ref]
 score=rd(f)['ipSAE']['10']
 scored.append(dict(id=f.parent.name,ipSAE10=score,pose_to_R60K_A=pose,jaccard=len(ps&original)/len(ps|original),contact_PAEmed_A=float(np.median(values)) if values else None,changes=changes,**eval_motif(f.with_name('model.pdb'))))
(d/'first-pass-interface-review.json').write_text(json.dumps(scored,indent=2))
print(json.dumps(scored))

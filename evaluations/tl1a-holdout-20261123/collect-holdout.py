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
import csv,fcntl,hashlib
w=p/'evaluations/tl1a-holdout-20261123'
refs={'tl_alt26_contact_28':p/'evaluations/tl1a-alternate-helix-position28-31-20261123/contact_retained/ESM','tl_alt28_surface_79T':r/'contact_retained/ESM'}
refs['tl_i79t_contact_53A']=p/'evaluations/tl1a-i79t-recurrent-interface-20261123/contact_retained/ESM'
rows=[]
for path in sorted(w.glob('seed*/seed*/*/result.json')):
 info=rd(path);cid=info['id'];seed=info['seed']
 t,b=split(parser.get_structure('current',path.with_name('model.pdb'))[0])
 td,bd=split(parser.get_structure('reference',refs[cid]/'seed46'/cid/'model.pdb')[0])
 _,pose,order,_,_=compare(t,b,td,bd,np.arange(80))
 old,_=pairs(td,bd,(0,1,2));new,h=pairs(t,b,order)
 assert len(b)==80 and info['target_msa_rows']==1024 and not info['templates']
 rows.append(dict(id=cid,seed=seed,ipSAE10=info['ipSAE']['10'],pose_RMSD_A=pose,contact_jaccard=len(old&new)/max(1,len(old|new)),overlaps=h,summary_path=str(path.relative_to(p))))
(w/'summary.json').write_text(json.dumps(rows,indent=2))
candidates={x['candidate_id']:x for x in csv.DictReader((p/'registry/candidates.tsv').open(),delimiter='\t')}
dest=p/'registry/evaluations.tsv'
with (p/'registry/.candidate-evaluation-write.lock').open('a') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 with dest.open() as handle:
  reader=csv.DictReader(handle,delimiter='\t'); fields=reader.fieldnames
  old={x['evaluation_id']:x for x in reader}
 for x in rows:
  identity=f"{w.name}:{x['id']}:{x['seed']}"
  matched=candidates[x['id']]
  old[identity]=dict(evaluation_id=identity,candidate_id=x['id'],sequence_sha256=matched['sequence_sha256'],target_id='TL1A',target_manifest_sha256='NA',
   evaluator_name='ESMFold2',evaluator_version='local native weights-xet calibration snapshot',evaluation_role='robustness',
   evaluation_config_sha256=hashlib.sha256((w/'run.py').read_bytes()).hexdigest(),seed=x['seed'],status='ok',started_at='NA',finished_at='NA',summary_path=x['summary_path'],
   notes='held-out seed, full 180 aa trimer with standard 1024-row MSA and no templates')
 tmp=dest.with_suffix('.holdout.tmp')
 with tmp.open('w') as f:
  writer=csv.DictWriter(f,fields,delimiter='\t');writer.writeheader();writer.writerows(old.values())
 tmp.replace(dest)
print(json.dumps(rows))

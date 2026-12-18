from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
a=PairwiseAligner();a.match_score=3;a.mismatch_score=-2;a.open_gap_score=-6;a.extend_gap_score=-.2
pdb=PDBParser(QUIET=True);cif=MMCIFParser(QUIET=True)
def seq(c):return ''.join(seq1(z.resname) for z in c if 'CA' in z)
def ca(c):return np.array([z['CA'].coord for z in c if 'CA' in z])
def fit(x,y):
 u=x.mean(0);v=y.mean(0);a,_,b=np.linalg.svd((x-u).T@(y-v));s=np.eye(3);s[-1,-1]=np.linalg.det(a@b);t=a@s@b;return t,v-u@t
def rms(x,y):return float(np.sqrt(np.sum((x-y)**2,axis=1).mean()))
rows=[]
for arm in ('anchored80','broad90'):
 d=r/arm
 for item in json.loads((d/'selected.json').read_text()):
  sid=item['id'];q=d/'ESM/seed46'/sid
  if not (q/'result.json').exists():continue
  ref=cif.get_structure('r',item['source'])[0]
  pred=pdb.get_structure('p',q/'model.pdb')[0]
  assert seq(pred['D'])==item['sequence']
  rb=next(c for c in ref if len(c)==len(item['sequence']));rt=[c for c in ref if c is not rb];assert len(rt)==3
  x=ca(pred['D']);y=ca(rb);s,w=fit(x,y)
  align=a.align(seq(pred['A']),seq(rt[0]))[0].indices
  u,v=align;keep=(u>=0)&(v>=0);u,v=u[keep],v[keep]
  fits=[]
  for order in itertools.permutations(rt):
   ca1=np.concatenate([ca(pred[k])[u] for k in 'ABC']);ca2=np.concatenate([ca(j)[v] for j in order])
   t,z=fit(ca1,ca2);j=np.argsort(np.linalg.norm(ca1@t+z-ca2,axis=1))[:int(len(ca1)*.8)]
   t,z=fit(ca1[j],ca2[j]);fits.append((rms(ca1[j]@t+z,ca2[j]),rms(x@t+z,y)))
  v=min(k[0] for k in fits);pr=min(k[1] for k in fits if k[0]<=v+.25)
  with np.load(q/'confidence-native.npz') as f:
   pl=float(f['plddt'].reshape(-1)[540:].mean())
  score=json.loads((q/'result.json').read_text())['ipSAE']['10']
  rows.append(dict(id=sid,ipSAE10=score,binder_pLDDT=pl,binder_fold_RMSD_A=rms(x@s+w,y),design_pose_RMSD_A=pr,target_aligned_positions=len(u)))
(r/'failure-geometry.json').write_text(json.dumps(rows,indent=2));print(rows)

import csv,json,itertools
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
E=Path.cwd(); parser=PDBParser(QUIET=True); sasa=ShrakeRupley(n_points=100)
def read(path):
 m=parser.get_structure('x',path)[0]
 ca={c.id:np.array([r['CA'].coord for r in c]) for c in m}
 b=m['D'].copy();sasa.compute(b,level='R')
 hydro=sum(r.sasa for r in b if seq1(r.resname) in 'AVILMFWYC')/sum(r.sasa for r in b)*100
 xyz={c.id:np.array([a.coord for a in c.get_atoms() if a.element!='H']) for c in m}
 clash=sum(int((cdist(z,xyz['D'])<1.5).sum()) for c,z in xyz.items() if c!='D')
 return ca,hydro,clash
def fit(x,y):
 a,b=x.mean(0),y.mean(0);u,s,v=np.linalg.svd((x-a).T@(y-b));r=u@np.diag([1,1,np.linalg.det(u@v)])@v
 return r,b-a@r
def metrics(a,b):
 names=tuple(sorted(set(a)-{'D'}))
 if len(names)==3:
  mask=slice(16,180)
 else:
  # Fixed mask derived from the archived lead and applied to all variants.
  lead=parser.get_structure('lead',E/'il7ra-holdout-20261125/seed54/il7_long_design_7_1/model.pdb')[0]
  x=np.array([r['CA'].coord for r in lead['A']]);y=np.array([r['CA'].coord for r in lead['D']])
  ids=np.where((cdist(x,y)<8).any(axis=1))[0]
  mask=np.array(sorted({j for i in ids for j in range(max(0,i-7),min(219,i+8))}))

 x=np.concatenate([b[c][mask] for c in names]); assert x.shape[0]>=(150 if len(names)==3 else 50)
 cs=lambda m,n:{(path,i,j) for c,path in zip(names,n) for i,j in zip(*np.where(cdist(m[c],m['D'])<8))}
 ca=cs(a,names);out=[]
 # Physical chain order is not guaranteed by PDB labels. Evaluate label permutations
 # and admit only proper rotations with sufficient fixed-core target agreement.
 for perm in itertools.permutations(names):
  y=np.concatenate([a[c][mask] for c in perm]);r,t=fit(x,y)
  gaps=np.linalg.norm(x@r+t-y,axis=1)
  keep=np.argsort(gaps)[:int(.80*len(gaps))];h,f=fit(x[keep],y[keep])
  core=float(np.sqrt(np.mean(gaps**2)));trim=float(np.sqrt((((x[keep]@h+f-y[keep])**2).sum(1)).mean()))
  rms=float(np.sqrt(np.mean(np.linalg.norm(b['D']@r+t-a['D'],axis=1)**2)))
  cb=cs(b,perm);jac=len(ca&cb)/max(1,len(ca|cb))
  out.append(dict(map=''.join(perm),target_core_rmsd_A=core,trimmed_target_rmsd_A=trim,binder_pose_rmsd_A=rms,contact_jaccard=jac))
 return out
pdirs={56:'two-track-surface-followup-20261125',57:'two-track-surface-expansion-20261125',59:'two-track-symmetry-review-20261125'}
parents={'TL1A':'tl_prospective_fixed_2','IL7RA':'il7_long_design_7_1'}
data=[]
for seed,w in pdirs.items():
 d=E/w
 tab=d/f'seed{seed}-registry.tsv'
 if not tab.exists():continue
 rows=list(csv.DictReader(tab.open(),delimiter='\t'))
 for t,parent in parents.items():
  z={r['candidate']:r for r in rows if r['target']==t}
  if parent not in z:continue
  p=z[parent];base,refhyd,hard=read(Path(p['source']).with_name('model.pdb'))
  for cid,r in z.items():
   m,h,c=read(Path(r['source']).with_name('model.pdb'))
   maps=metrics(base,m)
   good=[x for x in maps if x['target_core_rmsd_A']<=3]
   best=min(good,key=lambda x:(-x['contact_jaccard'],x['binder_pose_rmsd_A'])) if good else min(maps,key=lambda x:x['target_core_rmsd_A'])
   same=bool(good and best['binder_pose_rmsd_A']<=3 and best['contact_jaccard']>=.60)
   delta=float(r['best_pair_min'])-float(p['best_pair_min'])
   row=dict(target=t,seed=seed,candidate=cid,best_pair_min=float(r['best_pair_min']),worst_pair_min=float(r['worst_pair_min']),merged_min=float(r['merged_min']),delta_best=delta,delta_worst=float(r['worst_pair_min'])-float(p['worst_pair_min']),hydrophobic_SASA_pct=h,delta_hydro_pp=h-refhyd,hard_clashes=c,same_pose=same,**best,all_maps=maps,source=r['source'])
   data.append(row)
   print(t,seed,cid,round(delta,4),round(h-refhyd,2),round(best['target_core_rmsd_A'],2),round(best['binder_pose_rmsd_A'],2),round(best['contact_jaccard'],2),c)
d=E/'two-track-symmetry-review-20261125'
(d/'surface-retrospective.json').write_text(json.dumps(data,indent=2))

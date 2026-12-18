
import hashlib,json,sys,subprocess
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
old=r.parent/'pilot-20261121'
sid='design_1_1'
refold=old/'esmfold2-complex/predictions'/sid
prev=json.loads((old/'interface-review/summary.json').read_text())
ref=next(x for x in prev if x['id']==sid and x['engine']=='ESMFold2')
scope={'__file__':str(old/'review_complex.py')}
base=(old/'review_complex.py').read_text().split('\nrows=[]\n',1)[0]
# Keep scoring derivatives in the new review folder.
base=base.replace("out=r/'interface-review';out.mkdir(exist_ok=True)",f"out=Path({str(r/'interface-review')!r});out.mkdir(exist_ok=True)")
exec(compile(base,'reuse-review-complex','exec'),scope)
p=PDBParser(QUIET=True)
def ca(path):
 m=p.get_structure('m',path)[0]
 return [np.array([z['CA'].coord for z in c]) for c in m]
rx,rb=ca(refold/'model.pdb')
def estimate(path):
 x,b=ca(path)
 def fit(x,y):
  xm=x.mean(0);ym=y.mean(0);u,_,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);a=u@d@v;return a,ym-xm@a
 a,z=fit(x[16:209],rx[16:209]);ix=np.argsort(np.linalg.norm(x[16:209]@a+z-rx[16:209],axis=1))[:154]+16
 a,z=fit(x[ix],rx[ix])
 return float(np.sqrt(np.mean(np.sum((b@a+z-rb)**2,axis=1))))
meta_ref=json.loads((refold/'result.json').read_text())
design=next(x for x in scope['selected'] if x['id']==sid)
rows=[dict(ref,seed=42,pose_RMSD_to_seed42_A=0,contact_Jaccard_to_seed42=1)]
for i in [43,44,45]:
 d=r/f'seed{i}'/sid
 if not (d/'result.json').exists():continue
 meta=json.loads((d/'result.json').read_text())
 assert meta['seed']==i and all(meta[k]==meta_ref[k] for k in ['id','samples','loops','sampling_steps','msa_sha256','target_msa_rows','binder_msa','templates','precision'])
 with np.load(d/'confidence-native.npz') as z:
  v=scope['score'](sid,'ESMFold2','seed'+str(i),d/'model.cif',z['pae_angstrom'],design['complex_design'],design['sequence'])
 assert v['ipSAE']==meta['ipSAE']
 a,b=set(ref['contacts_uniprot']),set(v['contacts_uniprot'])
 v.update(seed=i,pose_RMSD_to_seed42_A=estimate(d/'model.pdb'),contact_Jaccard_to_seed42=len(a&b)/max(1,len(a|b)))
 rows.append(v)
(r/'recheck.json').write_text(json.dumps(rows,indent=2))
for v in rows:
 print(v['seed'],v['ipSAE'],v['pose_RMSD_to_seed42_A'],v['contact_Jaccard_to_seed42'],min(v['glycosite_ND2_distances_A'],key=lambda q:q[1]),v['crystal_NAG2_fixed_graft'])

cross=[]
a=set(ref['contacts_uniprot'])
for x in prev:
 if x['id']!=sid or x['engine']=='ESMFold2':continue
 d=old/'interface-review'/sid/(x['engine']+'_'+x['replicate'])/'model.pdb'
 b=set(x['contacts_uniprot'])
 cross.append(dict(engine=x['engine'],replicate=x['replicate'],ipSAE10=x['ipSAE']['10'],pose_RMSD_to_seed42_A=estimate(d),epitope_Jaccard_to_seed42=len(a&b)/max(1,len(a|b))))
(r/'cross-engine.json').write_text(json.dumps(cross,indent=2))
print(cross)

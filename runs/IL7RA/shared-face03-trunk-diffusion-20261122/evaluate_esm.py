
import json,hashlib
from pathlib import Path
from statistics import mean
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
old=r.parent/'interface-consensus-20261122'
sid='shared_face_03'
seq=json.loads((r/'inputs/sequences.json').read_text())[sid]
refold=old/'esmfold2-complex/predictions'/sid
prev=json.loads((old/'interface-review/summary.json').read_text())
refs=[x for x in prev if x['id']==sid and x['engine'] in ['AF2','OF3']]
scope={'__file__':str(old/'review_complex.py')}
base=(old/'review_complex.py').read_text().split('\nrows=[]\n',1)[0]
base=base.replace("out=r/'interface-review';out.mkdir(exist_ok=True)",f"out=Path({str(r/'interface-review')!r});out.mkdir(exist_ok=True)")
exec(compile(base,'base-contact-review','exec'),scope)
parser=PDBParser(QUIET=True)
def ca(path):
 m=parser.get_structure('m',path)[0]
 v=[np.array([z['CA'].coord for z in c]) for c in m]
 assert [len(x) for x in v]==[219,80]
 return v
def compare(a,b):
 x,c=a;y,d=b
 def fit(x,y):
  xm=x.mean(0);ym=y.mean(0);u,_,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);a=u@d@v;return a,ym-xm@a
 ix=np.arange(16,209);a,z=fit(x[ix],y[ix]);ix=ix[np.argsort(np.linalg.norm(x[ix]@a+z-y[ix],axis=1))[:154]]
 a,z=fit(x[ix],y[ix])
 return float(np.sqrt(np.mean(np.sum((c@a+z-d)**2,axis=1))))
raw0=json.loads((refold/'result.json').read_text())
msa=(r/'inputs/target.a3m').read_bytes()
assert hashlib.sha256(msa).hexdigest()==raw0['msa_sha256'] and msa.count(b'>')==535
design=next(x for x in scope['selected'] if x['id']==sid)
assert design['sequence']==seq
refcoords={(z['engine'],z['replicate']):ca(old/'interface-review'/sid/(z['engine']+'_'+z['replicate'])/'model.pdb') for z in refs}
rows=[]
for i,mode in [(int(p.name.rsplit('-',1)[1]),p.name.rsplit('-',1)[0]) for p in sorted(r.iterdir()) if p.is_dir() and p.name.rsplit('-',1)[-1].isdigit()]:
 d=r/f'{mode}-{i}'/sid
 if not (d/'result.json').exists():continue
 meta=json.loads((d/'result.json').read_text())
 assert meta['seed']==i and all(meta[k]==raw0[k] for k in ['id','samples','loops','sampling_steps','msa_sha256','target_msa_rows','binder_msa','templates','precision'])
 with np.load(d/'confidence-native.npz') as z:
  v=scope['score'](sid,'ESMFold2',mode+'-'+str(i),d/'model.cif',z['pae_angstrom'],design['complex_design'],seq)
 assert v['ipSAE']==meta['ipSAE']
 cs=ca(d/'model.pdb')
 aset=set(v['contacts_uniprot'])
 compare_rows=[]
 for o in refs:
  bset=set(o['contacts_uniprot'])
  key=(o['engine'],o['replicate'])
  compare_rows.append(dict(engine=key[0],replicate=key[1],pose_RMSD_A=compare(cs,refcoords[key]),epitope_jaccard=len(aset&bset)/max(1,len(aset|bset))))
 rows.append(dict(v,seed=i,mode=mode,cross_engine=compare_rows))
(r/'ESMFold2-recheck.json').write_text(json.dumps(rows,indent=2))
for v in rows:
 print(v['seed'],v['ipSAE'],v['pose_RMSD_A'],min(x['pose_RMSD_A'] for x in v['cross_engine']),max(x['epitope_jaccard'] for x in v['cross_engine']))

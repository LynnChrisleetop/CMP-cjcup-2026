from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser,MMCIFParser
from scipy.spatial.distance import cdist
v=Path(__file__).resolve().parent
root=v.parents[1]
pdb=PDBParser(QUIET=True)
cif=MMCIFParser(QUIET=True)
def ca(chain):return np.array([z['CA'].coord for z in chain])
def rms(x,y):
 x=x-x.mean(0);y=y-y.mean(0)
 u,_,w=np.linalg.svd(x.T@y)
 fix=np.diag([1,1,np.linalg.det(u@w)])
 return float(np.sqrt(np.mean(np.sum((x@u@fix@w-y)**2,axis=1))))
def audit(path,source=None):
 d=path.parent
 a=np.load(d/'confidence-native.npz')
 pae=a['pae_angstrom']
 m=pdb.get_structure('candidate',d/'model.pdb')[0]
 bind=ca(m['D'])
 dis=cdist(np.concatenate([ca(m[c]) for c in 'ABC']),bind)
 cross=[pae[:540,540:],pae[540:,:540].T]
 close=dis<=10
 native=[row.split() for row in (d/'model_10_10.txt').read_text().splitlines() if row.strip()]
 ctl=json.loads(path.read_text())
 row=dict(id=d.name,ipSAE10=ctl['ipSAE']['10'],ipSAE15=ctl['ipSAE']['15'],
   target_pair_ipSAE10=[float(k[5]) for k in native if len(k)>7 and k[0] in 'ABC' and k[1] in 'ABC' and k[4]=='max'],
   msa_sha256=ctl['msa_sha256'],binder_mean_plddt=float(np.mean([z['CA'].bfactor for z in m['D']])),
   close_pairs_10A=int(close.sum()),cross_PAE_lt10=[int((x<10).sum()) for x in cross],
   close_and_PAE_lt10=[int(((x<10)&close).sum()) for x in cross],
   closest_CA_A=float(dis.min()))
 if source is not None:row['binder_CA_RMSD_to_design_A']=rms(bind,ca(cif.get_structure('design',source)[0]['D']))
 return row
rows=[]
for arm in ('wide_anchor','core_anchor'):
 d=v/arm
 src={x['id']:x['source'] for x in json.loads((d/'generated.json').read_text())}
 for f in sorted((d/'ESM/seed46').glob('*/result.json')):
  rows.append(audit(f,src[f.parent.name]))
for sub,name in [('competition-panel-20261122','alt80_design_3_0'),('competition-expansion-20261122','alt80_R60K')]:
 f=root/'evaluations'/sub/'TL1A/seed46'/name/'result.json'
 rows.append(audit(f))
out=v/'low-score-audit.json'
tmp=out.with_suffix('.tmp')
tmp.write_text(json.dumps(rows,indent=2))
tmp.replace(out)
print(json.dumps(rows))

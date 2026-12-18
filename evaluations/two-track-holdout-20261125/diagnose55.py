import csv,json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
p=Path.cwd();w=p/'evaluations/two-track-holdout-20261125';parser=PDBParser(QUIET=True)
rows=[]
for r in csv.DictReader((w/'seed55-registry.tsv').open(),delimiter='\t'):
 f=Path(r['source']).parent
 m=np.load(f/'confidence-native.npz')['pae_angstrom']
 n=540 if r['target']=='TL1A' else 219
 q=parser.get_structure('x',f/'model.pdb')[0]
 t=np.array([a['CA'].coord for c in q if c.id!='D' for a in c]);b=np.array([a['CA'].coord for a in q['D']])
 r.update(target_to_binder_min_A=float(m[:n,n:].min()),binder_to_target_min_A=float(m[n:,:n].min()),contacts_CA_lt8=int((cdist(t,b)<8).sum()))
 if r['target']=='IL7RA':
  old=f.parents[1]/'seed54'/r['candidate']/'model.pdb';o=parser.get_structure('o',old)[0]
  y=np.array([a['CA'].coord for a in o['A']]);z=np.array([a['CA'].coord for a in o['D']])
  u,_,v=np.linalg.svd((t-t.mean(0)).T@(y-y.mean(0)));k=u@np.diag([1,1,np.linalg.det(u@v)])@v
  r['binder_RMSD_vs54_A']=float(np.sqrt((((b-t.mean(0))@k+y.mean(0)-z)**2).sum(1).mean()))
 rows.append(r)
(w/'seed55-decision-audit.json').write_text(json.dumps(rows,indent=2))
for r in rows:print(r['candidate'],r['contacts_CA_lt8'],r['target_to_binder_min_A'],r['binder_to_target_min_A'],r.get('binder_RMSD_vs54_A'))

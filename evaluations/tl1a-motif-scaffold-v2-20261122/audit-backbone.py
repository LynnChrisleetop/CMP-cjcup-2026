from itertools import groupby
from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from biotite import structure as st
from biotite.structure.io import pdb,pdbx
v=Path(__file__).resolve().parent
def load(path):
 if path.suffix=='.pdb':
  return pdb.PDBFile.read(path).get_structure(model=1)
 return pdbx.get_structure(pdbx.CIFFile.read(path),model=1)
def describe(path):
 a=load(path)
 bind=a[a.chain_id=='D']
 names={atom:bind[bind.atom_name==atom].coord for atom in ('CA','N','C','O')}
 order=bind[bind.atom_name=='CA'].res_id
 assert len(order)==80 and all(len(x)==80 for x in names.values())
 x=names['CA']
 sep=np.abs(np.arange(80)[:,None]-np.arange(80))
 distances=cdist(x,x)
 pairs=np.argwhere((distances<8)&(sep>=5)&np.triu(np.ones_like(distances,dtype=bool)))
 peptide=np.linalg.norm(names['C'][:-1]-names['N'][1:],axis=1)
 ca_distance=np.linalg.norm(x[:-1]-x[1:],axis=1)
 ss=''.join(st.annotate_sse(bind))
 runs=[]
 i=1
 for label,block in groupby(ss):
  k=len(list(block));runs.append([label,i,i+k-1]);i+=k
 return dict(ss=ss,secondary_runs=runs,nonlocal_CA_contacts=len(pairs),residues_with_nonlocal_contacts=int(len(np.unique(pairs))),max_CA_step_A=float(ca_distance.max()),max_peptide_CN_A=float(peptide.max()),peptide_CN_gt1p65=[int(x)+1 for x in np.flatnonzero(peptide>1.65)],radius_gyration_A=float(np.sqrt(((x-x.mean(0))**2).sum(axis=1).mean())),serial_ids=order.tolist())
rows={'control_bound':describe(v/'reference.pdb')}
for arm in ('wide_anchor','core_anchor'):
 d=v/arm
 rows[arm]={}
 for f in sorted((d/'outputs/intermediate_designs').glob('*.cif')):
  rows[arm][f.stem]=describe(f)
 for f in sorted((d/'ESM/seed46').glob('*/result.json')):
  rows[arm][f.parent.name]=describe(f.with_name('model.cif'))
(v/'backbone-audit.json').write_text(json.dumps(rows,indent=2))
for key,obj in [('ref',rows['control_bound']),*((name,obj) for arm in ('wide_anchor','core_anchor') for name,obj in rows[arm].items())]:
 print(key,obj['ss'],obj['nonlocal_CA_contacts'],round(obj['max_peptide_CN_A'],2),round(obj['radius_gyration_A'],2),obj['peptide_CN_gt1p65'])

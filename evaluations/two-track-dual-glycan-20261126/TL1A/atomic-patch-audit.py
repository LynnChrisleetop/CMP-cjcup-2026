from pathlib import Path
import csv,json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
w=Path(__file__).resolve().parent
E=w.parents[1]
p=E/'two-track-protocol-scaffold-20261125/crossover/matrix.tsv'
table=list(csv.DictReader(p.open(),delimiter='\t'))
parser=PDBParser(QUIET=True)
sasa=ShrakeRupley(n_points=100)
packs={}
for route in table:
 source=E/route['source']/'model.pdb'
 chain=parser.get_structure('bound_prediction',source)[0]['D'].copy()
 for atom in list(chain.get_atoms()):
  if atom.element in ('H','D'):atom.parent.detach_child(atom.id)
 sasa.compute(chain)
 eligible=[a for a in chain.get_atoms() if a.parent.resname in {'ALA','VAL','ILE','LEU','MET','PHE','TRP','TYR','PRO'} and a.element in ('C','S') and a.name not in ('C','CA','O','N') and a.sasa>=1.]
 ds=cdist([a.coord for a in eligible],[a.coord for a in eligible])
 patches={}
 for radius in (4.,5.,6.):
  remaining=set(range(len(eligible))); data=[]
  while remaining:
   seen={min(remaining)}; todo=list(seen);remaining.difference_update(seen)
   while todo:
    i=todo.pop();neighbors={int(k) for k in np.where(ds[i]<=radius)[0]}&remaining
    seen.update(neighbors);remaining.difference_update(neighbors);todo.extend(neighbors)
   data.append((sum(float(eligible[q].sasa) for q in seen),sorted({eligible[q].parent.id[1] for q in seen})))
  a,r=max(data,default=(0,[]))
  patches[str(radius)]=dict(largest_patch_A2=a,residues=r)
 key=route['profile'],int(route['seed']),route['candidate']
 packs[key]=dict(profile=key[0],seed=key[1],candidate=key[2],source=str(source),largest_patches=patches)
for (profile,seed,cid),row in packs.items():
 p0=packs[(profile,seed,'tl_prospective_fixed_2')]
 row['matched_delta_A2']={k:x['largest_patch_A2']-p0['largest_patches'][k]['largest_patch_A2'] for k,x in row['largest_patches'].items()}
out=dict(method='Geometric proxy: components of exposed hydrophobic side-chain C/S atoms in isolated conformation, Shrake-Rupley solvent accessible area, minimum 1 A2 per atom.',cases=list(packs.values()))
(w/'atomic-patch-audit.json').write_text(json.dumps(out,indent=2)+'\n')
for x in out['cases']:
 if x['candidate']!='tl_prospective_fixed_2':
  print(x['profile'],x['seed'],x['candidate'], {k:round(v,1) for k,v in x['matched_delta_A2'].items()})

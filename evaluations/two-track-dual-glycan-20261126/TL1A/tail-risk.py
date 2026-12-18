import json,re
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils.ProtParam import ProteinAnalysis
w=Path(__file__).resolve().parent/'tail-contrast'
item=json.loads((w/'panel.json').read_text())[0]
ident=item['id']
sequence=item['sequence']
analysis=ProteinAnalysis(sequence)
parser=PDBParser(QUIET=True)
def binder_atoms(model):
 return np.array([a.coord for a in model['D'].get_atoms() if a.element not in ('H','D')])
def distance(side,coord):
 return float(cdist(side,[coord]).min())
def atomic_patch(chain):
 chain=chain.copy()
 for atom in list(chain.get_atoms()):
  if atom.element in ('H','D'):atom.parent.detach_child(atom.id)
 ShrakeRupley(n_points=100).compute(chain)
 eligible=[a for a in chain.get_atoms() if a.parent.resname in {'ALA','VAL','ILE','LEU','MET','PHE','TRP','TYR','PRO'}
           and a.element in ('C','S') and a.name not in ('C','CA','O','N') and a.sasa>=1.]
 if not eligible:return {str(r):0. for r in (4,5,6)}
 ds=cdist([a.coord for a in eligible],[a.coord for a in eligible])
 maximum={}
 for radius in (4,5,6):
  remain=set(range(len(eligible)));largest=0
  while remain:
   visited={min(remain)};front=list(visited);remain.difference_update(visited)
   while front:
    i=front.pop();add=set(np.flatnonzero(ds[i]<=radius))&remain
    visited.update(add);front.extend(add);remain.difference_update(add)
   largest=max(largest,sum(float(eligible[q].sasa) for q in visited))
  maximum[str(radius)]=largest
 return maximum
def read(n):
 p=w/'inference'/f'seed{n}'/ident/'model.pdb'
 if not (p.parent/'result.json').is_file():return None
 model=parser.get_structure(f'seed{n}',p)[0]
 side=binder_atoms(model)
 target={}
 for protomer in 'ABC':
  residues=list(model[protomer])
  assert len(residues)==180
  target[protomer]=dict(N133_attachment_A=distance(side,residues[61]['ND2'].coord),
                         N229_attachment_A=distance(side,residues[157]['ND2'].coord),
                         tag_attachment_A=distance(side,residues[0]['N'].coord))
 control=parser.get_structure(f'parent{n}',w/'inference'/f'seed{n}'/'tl_prospective_fixed_2'/'model.pdb')[0]
 c0=atomic_patch(control['D']);c1=atomic_patch(model['D'])
 return dict(seed=n,file=str(p),distances=target,atomic_exposed_patch_delta_A2={k:v-c0[k] for k,v in c1.items()})
obs=json.loads((w/'observations.json').read_text())
bundle=dict(source='Unrelaxed local prediction coordinate checks. Attachment distances cannot establish glycan occupancy or full compatibility.',candidate=ident,
 sequence_properties=dict(length=len(sequence),potential_N_sequons=[m.start()+1 for m in re.finditer(r'N[^P][ST]',sequence)],
    charge_at_7_4=analysis.charge_at_pH(7.4),pI=analysis.isoelectric_point(),instability_index=analysis.instability_index()),
 geometry=[result for n in (72,73,74) if (result:=read(n)) is not None],
 developability_by_seed=[dict(seed=x['seed'],candidate=x['candidate_props'],parent=x['parent_props']) for x in obs])
(w/'independent-risk-audit.json').write_text(json.dumps(bundle,indent=2)+'\n')
print(json.dumps(dict(sequence=bundle['sequence_properties'],geometry=[dict(seed=x['seed'],N133_nearest_A=min(v['N133_attachment_A'] for v in x['distances'].values()),N229_nearest_A=min(v['N229_attachment_A'] for v in x['distances'].values()),tag_nearest_A=min(v['tag_attachment_A'] for v in x['distances'].values())) for x in bundle['geometry']])))

from pathlib import Path
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import json

w=Path(__file__).resolve().parent
base=w/'archive-complex/inference/seed112'
plan=json.loads((w/'archive-plan.json').read_text())
parser=PDBParser(QUIET=True)
side={'C','CA','N','O','CB'}
whole={}
for q in plan['candidates']:
  pairs={}
  for role,name in [('parent',q['comparator']),('variant',q['id'])]:
    folder=base/name
    model=parser.get_structure(name,folder/'model.pdb')[0]
    binder=[a for a in model['D'].get_atoms() if a.element not in ('H','D')]
    hits=[]
    for c in 'ABC':
      target=[a for a in model[c].get_atoms() if a.element not in ('H','D')]
      ds=cdist([a.coord for a in binder],[a.coord for a in target])
      for i,j in zip(*(ds<1.5).nonzero()):
        a,b=binder[i],target[j]
        hits.append(dict(binder_sites=[a.parent.id[1],a.parent.resname,a.name],
                         target_sites=[c,b.parent.id[1],b.parent.resname,b.name],distance_A=float(ds[i,j]),
                         only_sidechains_flexible=bool(a.name not in side or b.name not in side)))
    pairs[role]=dict(candidate_id=name,overlaps=hits)
  whole[q['family']]=pairs
(w/'seed112-paired-overlap.json').write_text(json.dumps(whole,indent=2)+'\n')
for k,r in whole.items():
 print(k,[(which,x['overlaps']) for which,x in r.items()])

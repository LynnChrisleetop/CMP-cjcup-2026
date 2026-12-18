from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser,PDBIO,Select
w=Path(__file__).resolve().parent
e=w.parents[2]
old=e/'two-track-protocol-scaffold-20261125/TL1A/rfd3/inference/seed69/tl_prospective_fixed_2/model.pdb'
model=PDBParser(QUIET=True).get_structure('ref',old)[0]
a=np.array([r['CA'].coord for r in model['A']])
abc=np.concatenate([[r['CA'].coord for r in model[ch]] for ch in 'ABC'])
b=np.array([i.coord for i in model['D'].get_atoms() if i.element!='H'])
folded_b=(w/'source-structure.path'); folded_b.write_text(str(old)+'\n')
nb=np.concatenate([[r['CA'].coord for r in model[ch]] for ch in 'BC'])
gly=np.array([list(model[ch])[j-1]['ND2'].coord for ch in 'ABC' for j in (62,158)])
same=cdist(a,a)
pools=[]
for i,x in enumerate(a):
 if min(cdist([x],b)[0])<13 or min(cdist([x],nb)[0])<10:continue
 if min(cdist([x],gly)[0])<12 or i in range(91,99):continue
 v=x-np.mean(abc,axis=0);v/=np.linalg.norm(v)
 q=x+9*v
 if cdist([q],abc).min()<9 or cdist([q],gly).min()<11:continue
 ids=[j for j in np.where((same[i]<10)&(same[i]>3))[0] if cdist([a[j]],b).min()>12 and cdist([a[j]],nb).min()>8 and cdist([a[j]],gly).min()>10]
 if len(ids)<3 or max(ids)-min(ids)<13:continue
 far=sorted(ids,key=lambda j:(same[i,j],j),reverse=True)
 pick=[i]
 for j in far:
  if all(same[j,k]>=4 for k in pick):pick.append(j)
  if len(pick)==4:break
 if len(pick)==4:
  pools.append((float(cdist([q],abc).min()+.1*cdist([q],b).min()),i,pick,q.tolist(),v.tolist()))
assert pools
score,i,pick,q,v=max(pools)
class Target(Select):
 def accept_chain(self,c):return c.id in 'ABC'
io=PDBIO();io.set_structure(model);io.save(str(w/'target.pdb'),Target())
anchors=sorted(int(j)+1 for j in pick)
design={'entities':[{'file':{'path':'target.pdb','include':[{'chain':{'id':c}} for c in 'ABC'],'binding_types':[{'chain':{'id':'A','binding':','.join(map(str,anchors))}}]}},{'protein':{'id':'D','sequence':'80'}}]}
(w/'design.yaml').write_text(json.dumps(design,indent=2)+'\n')
(w/'geometry-plan.json').write_text(json.dumps(dict(anchors=anchors,uni=[x+71 for x in anchors],anchor_chain='A',target_source=str(old),center=q,direction=v,new_patch_filter_min_distances_A={'existing_binder':12,'neighbor_CA':8,'potential_N133_N229_attachment':10},generator_draws=2,raw_fold_family_cap=1,hard_overlap_A=1.5),indent=2)+'\n')
print(anchors)

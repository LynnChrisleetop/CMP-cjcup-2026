
import json,runpy
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
f=runpy.run_path(str(r/'review_poses.py'))
refs=json.loads((r.parent/'independent-beta-v16-20261119/ipsae/source-index.json').read_text())
result=[]
for ref in refs:
    if ref['id']!='alt80_design_3_0':continue
    m=f['parser'].get_structure('x',Path(ref['folder'])/'model.pdb')[0]
    binder=m[ref['binder']]
    targets=[c for c in m if c.id!=binder.id]
    assert len(targets)==3 and all(len(c)==180 for c in targets) and len(binder)==80
    chains=targets+[binder]
    ca=[np.array([z['CA'].coord for z in c]) for c in chains]
    bx,bi=f['elements'](binder)
    contact=set()
    for k,c in enumerate(targets):
        tx,ti=f['elements'](c)
        i,j=np.where(cdist(bx,tx)<5)
        contact.update(zip([k]*len(i),ti[j].tolist(),bi[i].tolist()))
    tr,pr,j=f['compare'](ca,contact)
    result.append(dict(engine=ref['engine'],replicate=ref['replicate'],pose_RMSD_to_ESMFold2_seed42_A=pr,contact_Jaccard_to_ESMFold2_seed42=j,target_core_RMSD_A=tr))
assert len(result)==6
(r/'cross-model-pose-review.json').write_text(json.dumps(result,indent=2))
print(result)

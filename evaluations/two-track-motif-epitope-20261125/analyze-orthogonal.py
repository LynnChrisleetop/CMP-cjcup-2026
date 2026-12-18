import json
import sys
from pathlib import Path
import numpy as np
import common as c
from scipy.spatial.distance import cdist

work = c.root/'orthogonal'
protocol=c.read(work/'controls.json')
template=c.design_coordinates(dict(id='fixed2',source=protocol['reference'],binder_chain='D'),'TL1A')
rows=[]
for cid in protocol['candidates']:
    files=list((work/'results').glob(f'**/{cid}_model_0.pdb'))
    assert len(files)==1,(cid,files)
    f=files[0]
    model=c.load_model(f)
    assert set(k.id for k in model)==set('ABCD')
    profile=json.loads((work/'inputs'/f'{cid}.yaml').read_text())
    assert all(c.seq(model[ch])==c.target_seqs['TL1A'] for ch in 'ABC')
    assert c.seq(model['D'])==profile['sequences'][1]['protein']['sequence']
    mapped=({k.id:c.geometry.ca(k) for k in model})
    pose=c.design_pose(template,mapped,'TL1A')
    binder=[a for a in model['D'].get_atoms() if a.element not in ('H','D')]
    hard=[]
    anchor=[]
    for label in 'ABC':
        atoms=[a for a in model[label].get_atoms() if a.element not in ('H','D')]
        distances=cdist([a.coord for a in binder],[a.coord for a in atoms])
        for i,j in zip(*np.where(distances<1.5)):
            x,y=binder[i],atoms[j]
            hard.append(dict(binder_res=x.parent.id[1],binder_atom=x.name,target_chain=label,
                target_res=y.parent.id[1],target_atom=y.name,distance_A=float(distances[i,j])))
        x=list(model['D'])[54]['CB']
        y=list(model[label])[116]['OH']
        anchor.append(dict(chain=label,Lys55_CB_Tyr117_OH_A=float(np.linalg.norm(x.coord-y.coord))))
    confidence_file=f.parent/f'confidence_{cid}_model_0.json'
    d=c.read(confidence_file) if confidence_file.is_file() else {}
    rows.append(dict(candidate=cid,source=str(f.relative_to(c.project)),pose_to_control_template=pose,
                     hard_overlaps=hard,specific_pair_all_chains=anchor,
                     boltz_confidence={k:d[k] for k in ('ptm','iptm','protein_iptm','complex_plddt') if k in d}))
c.dump(work/'diagnostic.json',dict(mode='independent model diagnostic only',protocol=protocol,observations=rows))
for z in rows:
    p=z['pose_to_control_template']
    print(z['candidate'],round(p['binder_rmsd_A'],2),round(p['jaccard'],3),len(z['hard_overlaps']))

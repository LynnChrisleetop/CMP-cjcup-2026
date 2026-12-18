from pathlib import Path
from collections import Counter
from scipy.spatial.distance import cdist
import json,sys

work=Path(__file__).resolve().parent
legacy=work.parents[2]/'two-track-protocol-scaffold-20261125/TL1A/bindcraft'
sys.path.insert(0,str(legacy))
import screen_native as s

collection=json.loads((work/'native-trajectory.json').read_text())
row=collection[0]
p=Path(row['source'])
raw=s.relabel(s.PDB.get_structure('native',p)[0])
normalized=s.PDB.get_structure('norm',work/'normalized'/p.name)[0]
backbone={'N','CA','C','O'}
records={}
for label,model in [('raw',raw),('normalized',normalized)]:
    pairs=[]
    binder=s.heavy(model['D'])
    for ch in 'ABC':
        target=s.heavy(model[ch])
        d=cdist([a.coord for a in binder],[a.coord for a in target])
        for i,j in zip(*(d<1.5).nonzero()):
            a,b=binder[i],target[j]
            which=(
                'backbone_both' if a.name in backbone and b.name in backbone else
                'backbone_one_side' if a.name in backbone or b.name in backbone else 'sidechain_both'
            )
            pairs.append(dict(binder=[a.parent.id[1],a.parent.resname,a.name],
                               target=[ch,b.parent.id[1],b.parent.resname,b.name],
                               distance_A=float(d[i,j]),type=which))
    records[label]=dict(pairs=pairs,counts=dict(Counter(x['type'] for x in pairs)),minimum_A=min(x['distance_A'] for x in pairs))
(work/'native-clash-detail.json').write_text(json.dumps(records,indent=2)+'\n')
for label,x in records.items():
    print(label,x['counts'],x['minimum_A'])
    print('both backbone',[(r['binder'],r['target']) for r in x['pairs'] if r['type']=='backbone_both'])

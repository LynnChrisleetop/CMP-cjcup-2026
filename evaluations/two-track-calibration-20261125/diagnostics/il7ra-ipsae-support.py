#!/usr/bin/env python3
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

here=Path(__file__).resolve().parent
archive=runpy.run_path(str(here/'archive-diagnostics.py'))
data=archive['IL']
known=json.loads((data/'registry.json').read_text())
read=archive['read_candidate']
ca=archive['ca']
stats=archive['summary']

def scored(pae):
    valid=pae<10.
    counts=valid.sum(1)
    d0=np.maximum(1.,1.24*np.cbrt(np.maximum(26,counts)-15.)-1.8)
    weights=1./(1.+(pae/d0[:,None])**2)
    scores=(weights*valid).sum(1)/np.maximum(counts,1.)
    return valid,weights,int(scores.argmax()),scores,d0

def comparison(candidate,direction):
    matrices=[]
    local=[]
    for seed in (46,60):
        record=read(data/f'seed{seed}'/candidate)
        forward,reverse=record['matrices']['A']
        contact=cdist(ca(record['model']['A']),ca(record['model']['D']))<8
        p=forward if direction=='A_to_D' else reverse.T
        local.append(contact if direction=='A_to_D' else contact.T)
        a,w,i,score,d0=scored(p)
        expected=next(q[direction] for q in known if q['seed']==seed and q['candidate']==candidate)
        assert abs(float(score[i])-expected)<0.000001,(seed,direction,score[i],expected)
        matrices.append((p,a,w,i,score,d0))
    common_contact=local[0]&local[1]
    selected=[]
    for key in sorted({x[3] for x in matrices}):
        first,second=[x[1][key] for x in matrices]
        common=first&second
        windows={}
        for seed,(p,a,w,i,score,d0),contact in zip((46,60),matrices,local):
            windows[str(seed)]=dict(maximizer=key==i,own_score=float(score[key]),
              total_support=int(a[key].sum()),common_support_n=int(common.sum()),
              d0_A=float(d0[key]),pae_common_support=stats(p[key][common]),
              pae_support=stats(p[key][a[key]]),validated_contacts=int((a[key]&contact[key]).sum()),
              common_validated_contacts=int((common&common_contact[key]).sum()))
        selected.append(dict(aligned_index1=key+1,by_seed=windows))
    return selected

output={name:{dr:comparison(name,dr) for dr in ('A_to_D','D_to_A')} for name in (archive['IND'],archive['LEAD'])}
(here/'il7ra-ipsae-support.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
for name,dir_ in output.items():
    print(name)
    for direction,rows in dir_.items():
        print(direction,[(r['aligned_index1'],{s:(d['maximizer'],round(d['own_score'],3),d['total_support'],round(d['pae_common_support']['median'],2),d['validated_contacts']) for s,d in r['by_seed'].items()}) for r in rows])

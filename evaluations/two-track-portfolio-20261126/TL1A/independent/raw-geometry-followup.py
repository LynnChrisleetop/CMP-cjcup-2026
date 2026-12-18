from pathlib import Path
from itertools import permutations
from scipy.spatial.distance import cdist
import numpy as np

work=Path(__file__).resolve().parent
screen=work/'screen.py'
scope={'__file__':str(screen)}
exec(compile(screen.read_text().split('\naudit=[]',1)[0],str(screen),'exec'),scope)
c=scope['c']
ref=scope['refs']
raw=work/'raw'
backbone={'C','CA','N','O'}
def footprint(m):
    b=c.geometry.ca(m['D'])
    return {(ch,i) for ch in 'ABC' for i in np.flatnonzero((cdist(c.geometry.ca(m[ch]),b)<8.).any(1))}
def audit(m,ref):
    x=footprint(m)
    y=footprint(ref)
    fits=[]
    for order in permutations('ABC'):
        mp=dict(zip('ABC',order))
        a=np.concatenate([c.geometry.ca(m[k])[16:] for k in 'ABC'])
        b=np.concatenate([c.geometry.ca(ref[mp[k]])[16:] for k in 'ABC'])
        _,_,r=c.geometry.fit(a,b)
        z={(mp[k],i) for k,i in x}
        j=len(z&y)/max(1,len(z|y))
        fits.append(dict(chain_map=''.join(order),core_rmsd_A=r,footprint_jaccard=j))
    reasonable=[x for x in fits if x['core_rmsd_A']<=3]
    best=max(reasonable,key=lambda x:x['footprint_jaccard']) if reasonable else min(fits,key=lambda x:x['core_rmsd_A'])
    return dict(**best,reliable=bool(reasonable))
out={}
for f in sorted(raw.glob('design_*_model_0.cif.gz')):
    k=f.name.split('design_',1)[1].split('_0_model_0.cif.gz')[0]
    m,old=scope['envelope'](f,k)
    pairs=[]
    binder=scope['heavy'](m['D'])
    for ch in 'ABC':
        atoms=scope['heavy'](m[ch])
        distances=cdist(scope['points'](binder),scope['points'](atoms))
        for i,j in zip(*(distances<1.5).nonzero()):
            b,t=binder[i],atoms[j]
            pairs.append(dict(binder=[b.parent.id[1],b.parent.resname,b.name],
                              target=[ch,t.parent.id[1],t.parent.resname,t.name],distance_A=float(distances[i,j]),
                              both_backbone=b.name in backbone and t.name in backbone))
    out[k]=dict(original_gate=old['rejections'],hard_atoms=pairs,robust_footprints={label:audit(m,v) for label,v in ref.items()})
c.dump(work/'raw-geometry-followup.json',out)
for k,v in out.items():
    print(k,v['hard_atoms'],{n:(a['reliable'],round(a['footprint_jaccard'],3)) for n,a in v['robust_footprints'].items()})

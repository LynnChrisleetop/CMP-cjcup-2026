from pathlib import Path
import json,sys,math
import numpy as np
from scipy.spatial.distance import cdist
import screen as s
work=Path(__file__).resolve().parent
name=sys.argv[1]
folder=work/name
ids=json.loads((folder/'nominees.json').read_text())
path=work/'validate.py'
prefix=path.read_text().split("try:\n    if len(sys.argv)>2:",1)[0]
scope={'__file__':str(path)}
exec(compile(prefix,str(path),'exec'),scope)
fasta=s.bridge/name/'inputs'/'target.fasta'
target=''.join(fasta.read_text().splitlines()[1:])
results=[]
for row in ids:
    cid=row['id']
    p=folder/'seed61'/cid
    if not (p/'result.json').is_file():continue
    m=scope['bridge'].context['read'](p/'model.pdb')[0]
    ref=scope['design_coordinates'](row,target)
    measured=scope['design_pose'](ref,m)
    confidence=np.load(p/'confidence-native.npz')
    raw=confidence['pae_angstrom']
    plddt=np.asarray(confidence['plddt']).squeeze()
    binder_fold_RMSD=s.fit(m['D'],ref['D'])[-1]
    binder_plddt=float(plddt[-len(m['D']):].mean())
    metric=scope['bridge'].scores(raw,name)
    d=len(raw)-len(m['D'])
    directions={}
    for n,ch in enumerate('ABC' if name=='TL1A' else 'A'):
        target_slice=slice(n*len(target),(n+1)*len(target))
        a,b=raw[target_slice,d:],raw[d:,target_slice].T
        contacts=cdist(m[ch],m['D'])<8
        directions[ch]=dict(target_to_binder_low_pae=int((a<10).sum()),
                binder_to_target_low_pae=int((b<10).sum()),min_target_to_binder_A=float(a.min()),
                min_binder_to_target_A=float(b.min()),contact_pairs=int(contacts.sum()),
                contact_PAE_median_forward=float(np.median(a[contacts])) if contacts.any() else None,
                contact_PAE_median_reverse=float(np.median(b[contacts])) if contacts.any() else None)
    results.append(dict(candidate=cid,geometry_gate_binder_burial_A2=row['binder_backbone_burial_A2'],
                  result=metric,pose=measured,directional_PAE=directions,
                  binder_only_aligned_RMSD_A=binder_fold_RMSD,binder_complex_plddt=binder_plddt))
(folder/'screen-diagnostics.json').write_text(json.dumps(results,indent=2)+'\n')
for row in results:
 print(row['candidate'],round(row['result']['best_pair_min'],4),round(row['pose']['binder_RMSD_A'],2),
       round(row['pose']['Jaccard'],3))

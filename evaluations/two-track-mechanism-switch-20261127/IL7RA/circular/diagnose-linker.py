from portfolio_geometry import load,xyz,ca,glycan,read,save,r
import numpy as np
from scipy.spatial.distance import cdist
rows=[]
for x in read(r/'raw-geometry.json'):
 g=x['geometry']
 print(x['tag'],x['old_fixed_backbone_RMSD_A'],x['max_peptide_CN_A'],x['raw_hard_overlaps'],g['binder_backbone_burial_A2'],x['multi_conformer_support'])
panel={a['id']:a for a in read(r/'panel.json')}
for name,row in read(r/'monomer/results.json').items():
 q=panel[name]
 x=load(q['source']);y=load(row['prediction_path'])['A']
 base=ca(x['D']); mod=ca(y)
 rot,t=glycan.fit(mod,base)
 d=np.linalg.norm(mod@rot+t-base,axis=1)
 sites={}
 for j in (75,77,79,158,159,161):
    a=xyz(x['A'][j-20])
    b=[i for i,k in enumerate(x['D'],1) if cdist(a,xyz(k)).min()<=5]
    if not b:continue
    sites[j]=dict(binder_positions=b,average_CA_deviation_A=float(d[np.array(b)-1].mean()))
 n=len(x['D'])-76
 c=[float(z['CA'].bfactor) for z in y]
 scale=100 if max(c)<=1.01 else 1.
 v=np.array(c)*scale
 out=dict(candidate_id=name,PLDDT=float(v.mean()),linker_plddt=v[36:36+n].tolist(),
         D2_position_diagnostics={k:v for k,v in sites.items() if k in (158,159,161)},
         fold_per_residue_deviation_A=d.tolist(),all_anchor_deviation=sites)
 rows.append(out)
 print(name,out['linker_plddt'],out['D2_position_diagnostics'])
save(r/'linker-diagnosis.json',rows)

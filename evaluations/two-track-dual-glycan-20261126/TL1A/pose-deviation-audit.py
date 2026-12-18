from pathlib import Path
import json
import numpy as np
from Bio.PDB import PDBParser
w=Path(__file__).resolve().parent/'fixed-backbone'
dec=json.loads((w/'decisions.json').read_text())
P=PDBParser(QUIET=True)
def ca(c): return np.array([r['CA'].coord for r in c])
def rms(d): return float(np.sqrt(np.mean(np.square(d))))
summary=[]
for cell in dec.get('observations',[]):
 i=cell['candidate'];seed=cell['seed']
 source=next(x for x in json.loads((w/'panel.json').read_text()) if x['id']==i)
 ref=P.get_structure('ref',source['source'])[0]
 cand=P.get_structure('pred',w/f'inference/seed{seed}/{i}/model.pdb')[0]
 mapping=dict(zip(cell['pose_to_source']['chain_map'],'ABC'))
 x=np.concatenate([ca(cand[mapping[c]])[16:] for c in 'ABC'])
 y=np.concatenate([ca(ref[c])[16:] for c in 'ABC'])
 a=x.mean(0);b=y.mean(0);u,_,vt=np.linalg.svd((x-a).T@(y-b))
 s=np.eye(3);s[2,2]=np.linalg.det(u@vt);rot=u@s@vt;t=b-a@rot
 d=np.linalg.norm(ca(cand['D'])@rot+t-ca(ref['D']),axis=1)
 spans=[(1,20),(21,25),(26,51),(52,60),(61,80)]
 metrics=[dict(position=[lo,hi],rmsd_A=rms(d[lo-1:hi]),n_over3=int((d[lo-1:hi]>3).sum()),squared_error_fraction=float((d[lo-1:hi]**2).sum()/(d**2).sum())) for lo,hi in spans]
 summary.append(dict(id=i,seed=seed,regions=metrics,per_residue_A=d.tolist(),total_rmsd_A=rms(d),fixed_motif_rmsd_A=rms(d[np.array(source['motif_positions'])-1]),position_outliers=[int(k+1) for k in np.where(d>5)[0]]))
(w/'pose-deviation-audit.json').write_text(json.dumps(summary,indent=2)+'\n')
for x in summary:print(x['total_rmsd_A'],x['fixed_motif_rmsd_A'],x['regions'])

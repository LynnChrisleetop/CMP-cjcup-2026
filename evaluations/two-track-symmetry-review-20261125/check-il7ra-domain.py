from pathlib import Path
import numpy as np,json
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
w=Path(__file__).resolve().parent;e=w.parent
p=PDBParser(QUIET=True)
def ca(f):return {c.id:np.array([r['CA'].coord for r in c]) for c in p.get_structure('a',f)[0]}
target='il7ra_surface_followup_1'
lead=ca(e/'il7ra-holdout-20261125/seed54/il7_long_design_7_1/model.pdb')
ix=np.where((cdist(lead['A'],lead['D'])<8).any(axis=1))[0]
local=np.asarray(sorted({j for i in ix for j in range(max(0,i-7),min(219,i+8))}))
a=ca(e/'two-track-surface-followup-20261125/IL7RA/refold/seed56'/target/'model.pdb')
b=ca(w/'IL7RA/refold/seed59'/target/'model.pdb')
def calc(ix):
 x,y=b['A'][ix],a['A'][ix]
 u,_,v=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)));r=u@np.diag([1,1,np.linalg.det(u@v)])@v
 fit=lambda z:(z-x.mean(0))@r+y.mean(0)
 rms=lambda x,y:float(np.sqrt(((x-y)**2).sum(1).mean()))
 return dict(n=len(ix),target_RMSD_A=rms(fit(x),y),binder_RMSD_A=rms(fit(b['D']),a['D']))
contacts=lambda m:set(zip(*np.where(cdist(m['A'],m['D'])<8)))
aa,bb=contacts(a),contacts(b)
o=dict(full=calc(np.arange(219)),local=calc(local),contact_jaccard=len(aa&bb)/max(1,len(aa|bb)),mask_1based=(local+1).tolist())
(w/'il7ra-followup1-domain-check.json').write_text(json.dumps(o,indent=2))
print({k:o[k] for k in ('full','local','contact_jaccard')})

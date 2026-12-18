from pathlib import Path
from collections import Counter
import json
import numpy as np
from rfd3.inference.input_parsing import DesignInputSpecification
cfg=json.load(open('design.json'))
obs={}
for key,opts in cfg.items():
    array,_=DesignInputSpecification(**opts).build(return_metadata=True)
    d=array[array.chain_id=='D']
    missing=[]
    for i in np.unique(d.res_id):
        res=d[d.res_id==i]
        name='CA' if res.res_name[0]=='GLY' else 'CB'
        if np.sum(res.atom_name==name)!=1:
            missing.append((int(i),str(res.res_name[0]),list(res.atom_name)))
    assert not missing,missing
    ca=array.atom_name=='CA'
    fixed=Counter(array.chain_id[ca & array.is_motif_atom_with_fixed_coord])
    assert fixed=={'D':10,'A':219},fixed
    obs[key]=dict(no_missing_representative_atoms=True,fixed_CA_by_chain=fixed,total_binder_residues=len(np.unique(d.res_id)))
Path('cb-verified-preflight.json').write_text(json.dumps(obs,indent=2)+chr(10))
print(obs)

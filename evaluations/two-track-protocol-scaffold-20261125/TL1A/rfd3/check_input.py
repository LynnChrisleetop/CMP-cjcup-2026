import json
import sys
from pathlib import Path
from collections import Counter
import numpy as np
from rfd3.inference.input_parsing import DesignInputSpecification
w=Path(__file__).resolve().parent
specs=json.loads((w/'design.json').read_text())
data=json.loads((w.parent/'matched-input-audit.json').read_text())
summary=[]
for name,x in specs.items():
    obj=DesignInputSpecification(**x)
    arr, meta=obj.build(return_metadata=True)
    items=[]
    for chain in sorted(set(arr.chain_id)):
        i=arr.chain_id==chain
        s=arr[i]
        positions=sorted({int(r) for r,a in zip(s.res_id,s.atom_name) if a=='CA'})
        fixed=sorted({int(r) for r,a,z in zip(s.res_id,s.atom_name,s.is_motif_atom_with_fixed_coord) if a=='CA' and z})
        assert len(positions) in (80,180),(chain,len(positions))
        assert len(fixed)==(14 if len(positions)==80 else 180),(chain,len(fixed))
        if len(positions)==80:
            assert fixed==data['binder_motif_positions_in_products'][name],fixed
            details=[([int(r),str(n)] for r,n,a,z in zip(s.res_id,s.res_name,s.atom_name,s.is_motif_atom_with_fixed_coord) if a=='CA' and z)]
        items.append(dict(output_chain=chain,residues=len(positions),fixed_CA=fixed))
    assert len(items)==4
    summary.append(dict(id=name,chains=items,atom_count=len(arr.atom_name)))
(w/'input-preflight.json').write_text(json.dumps(summary,indent=2)+'\n')
print([(z['id'],[(q['output_chain'],q['residues'],len(q['fixed_CA'])) for q in z['chains']]) for z in summary])

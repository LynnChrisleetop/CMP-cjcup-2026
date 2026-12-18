from collections import Counter
from pathlib import Path
from rfd3.inference.input_parsing import DesignInputSpecification
import json

work=Path(__file__).resolve().parent
records={}
for label,data in json.loads((work/'design.json').read_text()).items():
    obj=DesignInputSpecification(**data)
    arr,metadata=obj.build(return_metadata=True)
    ca=arr.atom_name=='CA'
    total=Counter(arr.chain_id[ca])
    fixed=Counter(arr.chain_id[ca & arr.is_motif_atom_with_fixed_coord])
    hypothetical=int(label.rsplit('_',1)[-1])
    assert sorted(total.values())==[hypothetical,180,180,180],(label,total)
    assert sorted(fixed.values())==[180,180,180],(label,fixed)
    records[label]=dict(CA_by_output_chain=total,fixed_CA_by_output_chain=fixed)
(work/'input-preflight.json').write_text(json.dumps(records,indent=2)+'\n')
print(json.dumps(records))

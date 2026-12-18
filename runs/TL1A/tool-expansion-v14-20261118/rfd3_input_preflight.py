
from pathlib import Path
import json
from rfd3.inference.input_parsing import DesignInputSpecification
r=Path(__file__).resolve().parent;d=json.loads((r/'inputs/rfd3-inputs.json').read_text());records=[]
for name,s in d.items():
 s['input']=str(r/'inputs'/s['input'])
 spec=DesignInputSpecification.safe_init(**s)
 aa,meta=spec.build(return_metadata=True)
 records.append({'name':name,'atom_count':len(aa),'chain_ids':sorted(set(aa.chain_id.tolist()))})
 print(records[-1],flush=True)
(r/'rfd3-input-preflight.json').write_text(json.dumps(records,indent=2))

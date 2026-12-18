from pathlib import Path
from rfd3.inference.input_parsing import DesignInputSpecification
import json
import numpy as np

work=Path(__file__).resolve().parent
plan=json.loads((work/'design.json').read_text())
records={}
for name,raw in plan.items():
    obj=DesignInputSpecification(**raw)
    aa=obj.atom_array_input
    cols=aa.get_annotation_categories()
    annotations={}
    for selection,col,value in [('select_hotspots','is_atom_level_hotspot',1),
                                ('select_partially_buried','rasa_bin',1),('select_hbond_acceptor','active_acceptor',1)]:
        expected=[(k[0],int(k[1:]),e) for k,e in (raw.get(selection) or {}).items()]
        found=[]
        if col in cols:
            sel=aa.get_annotation(col)==value
            found=[(str(k),int(i),str(a)) for k,i,a in zip(aa.chain_id[sel],aa.res_id[sel],aa.atom_name[sel])]
        assert set(found)==set(expected),(name,col,found,expected)
        annotations[col]=found
    records[name]=annotations
(work/'conditioning-annotations.json').write_text(json.dumps(records,indent=2)+'\n')
print('verified exact hotspot, RASA and polar annotations',list(records))

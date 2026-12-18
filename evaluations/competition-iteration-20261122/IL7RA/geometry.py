from pathlib import Path
import json,numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser
r=Path(__file__).resolve().parent
records=json.loads((r/'generated.json').read_text())
parser=MMCIFParser(QUIET=True)
for item in records:
 m=parser.get_structure(item['id'],item['structure'])[0]
 t,b=sorted(m,key=len,reverse=True)
 coords=lambda c:[a.coord for a in c.get_atoms() if a.element not in ('H','D')]
 x=cdist(coords(t),coords(b))
 item['target_observed_length']=len(t)
 item['closest_A']=float(x.min())
 item['heavy_pairs_below_1_5_A']=int((x<1.5).sum())
 item['heavy_pairs_below_5_A']=int((x<5).sum())
print([(x['id'],x['closest_A'],x['heavy_pairs_below_1_5_A'],x['heavy_pairs_below_5_A']) for x in records])
(r/'geometry.json').write_text(json.dumps(records,indent=2))

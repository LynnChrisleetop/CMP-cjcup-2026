import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
p=r.parents[2]
i=p/'runs/IL7RA'
v=i/'interface-consensus-20261122/interface-review/shared_face_03'
g=i/'shared-face03-recheck-20261122/OF3-N182'
parser=PDBParser(QUIET=True)
rows=[]
for f in sorted(v.glob('*/model.pdb')):
 t,b=list(parser.get_structure('x',f)[0])
 assert [len(t),len(b)]==[219,80]
 last=list(t)[-1]
 assert last.resname=='ASP'
 ba=np.array([a.coord for a in b.get_atoms() if a.element not in ('H','D')])
 dist=float(cdist([last['CA'].coord],ba).min())
 near=[int(k+1) for k,z in enumerate(b) if cdist([last['CA'].coord],[a.coord for a in z if a.element not in ('H','D')]).min()<=28]
 rows.append(dict(model=f.parent.name,last_target_residue=239,CA_to_binder_min_A=dist,binder_positions_in_28_A=near))
gly=[]
for q in json.loads((g/'summary.json').read_text()):
 f=g/f"seed{q['seed']}-N182.pdb"
 gm=parser.get_structure('g',f)[0]
 t,b=gm['A'],gm['D']
 ga=[a for z in t if z.resname=='NAG' for a in z if a.element not in ('H','D')]
 if not ga:ga=[a for a in parser.get_structure('g',f).get_atoms() if a.parent.resname=='NAG' and a.element not in ('H','D')]
 assert ga
 bd=[a for z in b if z.id[0]==' ' for a in z if a.element not in ('H','D')]
 md=float(cdist([a.coord for a in ga],[a.coord for a in bd]).min())
 assert abs(md-q['binder_min_A'])<.02
 gly.append(dict(seed=q['seed'],min_A=md,binder_overlap=q['binder_overlap'],target_overlap=q['target_overlap']))
(r/'construct-audit.json').write_text(json.dumps(dict(his_geometry=rows,glycan=gly,his_scope='C-terminal Asp239 anchor to binder, 28 Å reach proxy for direct His6 appendage; exact linker length and tag architecture unverified, no explicit tag ensemble'),indent=2))
print(rows,gly)

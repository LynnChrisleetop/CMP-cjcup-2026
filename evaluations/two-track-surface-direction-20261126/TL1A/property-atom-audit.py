from pathlib import Path
import json,sys
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
w=Path(__file__).resolve().parent/'property-pair'
scope={}
legacy=w.parents[2]/'two-track-dual-glycan-20261126/TL1A/tail-risk.py'
s=legacy.read_text().split('def atomic_patch(',1)[1].split('def read(',1)[0]
exec(compile('def atomic_patch('+s,str(legacy),'exec'),globals(),scope)
fn=scope['atomic_patch']
obs=json.loads((w/'observations.json').read_text()) if (w/'observations.json').is_file() else []
parser=PDBParser(QUIET=True);out=[]
for x in obs:
 seed=x['seed'];cid=x['candidate'];path=w/'inference'/f'seed{seed}'
 required=(cid,x['parent'],'tl_prospective_fixed_2')
 if not all((path/i/'model.pdb').is_file() for i in required):continue
 area={i:fn(parser.get_structure(i,path/i/'model.pdb')[0]['D']) for i in required}
 out.append(dict(seed=seed,candidate=cid,parent=x['parent'],absolute_atomic_patch_A2=area,
  delta_atomic_patch_A2={k:area[cid][k]-area[x['parent']][k] for k in area[cid]},
  decision_lanes=x['remaining_lanes'],decision_residue_graph_props=x['candidate_props'],parent_residue_graph_props=x['parent_props']))
(w/'atom-surface-evidence.json').write_text(json.dumps(out,indent=2)+'\n')
for a in out:print(a['seed'],a['candidate'],a['delta_atomic_patch_A2'])

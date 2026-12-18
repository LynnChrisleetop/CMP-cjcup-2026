from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

work=Path(__file__).resolve().parent
source=work.parents[1]/'two-track-dual-glycan-20261126/TL1A/tail-risk.py'
part=source.read_text().split('def atomic_patch(',1)[1].split('def read(',1)[0]
scope={}
exec(compile('def atomic_patch('+part,str(source),'exec'),globals(),scope)
patch=scope['atomic_patch']
base=work/'archive-complex/inference'
parser=PDBParser(QUIET=True)
records={}
for seed in (86,87,88):
    cases={label:base/f'seed{seed}'/label/'model.pdb' for label in ('alt80_L78N','alt80_design_3_0')}
    if not all(p.is_file() for p in cases.values()):continue
    areas={lab:patch(parser.get_structure(lab,p)[0]['D']) for lab,p in cases.items()}
    delta={k:areas['alt80_L78N'][k]-areas['alt80_design_3_0'][k] for k in areas['alt80_L78N']}
    records[seed]=dict(absolute_areas_A2_by_connectivity_radius=areas,candidate_minus_parent_A2=delta)
dest=work/'archive-atomic-surface.json'
dest.write_text(json.dumps(records,indent=2)+'\n')
print(json.dumps(records))

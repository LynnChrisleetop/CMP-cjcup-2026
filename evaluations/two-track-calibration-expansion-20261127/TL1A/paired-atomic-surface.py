from pathlib import Path
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import json
import numpy as np

work=Path(__file__).resolve().parent
source=work.parents[1]/'two-track-dual-glycan-20261126/TL1A/tail-risk.py'
schema=source.read_text().split('def atomic_patch(',1)[1].split('def read(',1)[0]
namespace={}
exec(compile('def atomic_patch('+schema,str(source),'exec'),globals(),namespace)
patch=namespace['atomic_patch']
plan=json.loads((work/'archive-plan.json').read_text())
base=work/'archive-complex/inference'
parser=PDBParser(QUIET=True)
rows=[]
for n in (plan['screen_seed'],*plan['holdout_seeds']):
    for case in plan['candidates']:
        models={(key):base/f'seed{n}'/key/'model.pdb' for key in (case['id'],case['comparator'])}
        if not all((f.parent/'result.json').is_file() for f in models.values()):continue
        a={k:patch(parser.get_structure(k,f)[0]['D']) for k,f in models.items()}
        delta={k:a[case['id']][k]-a[case['comparator']][k] for k in a[case['id']]}
        rows.append(dict(seed=n,candidate=case['id'],comparator=case['comparator'],
            patch_area_A2_by_contact_radius=a,paired_delta_A2=delta))
(work/'paired-atomic-surface.json').write_text(json.dumps(rows,indent=2)+'\n')
print([(x['seed'],x['candidate'],x['paired_delta_A2']) for x in rows])

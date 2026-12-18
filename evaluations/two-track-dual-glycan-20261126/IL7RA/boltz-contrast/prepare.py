from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys

import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
alt=work.parent/os.environ.get('IL7_SOURCE_ARM','route-a')
project=work.parents[3]
previous=project/'evaluations/two-track-motif-epitope-20261125/IL7RA'
cmd_previous=json.loads((previous/'generation-command.json').read_text())
base=json.loads((alt/'alternate-preregister.json').read_text())
arm_source=alt/'conformers/lead62.pdb'
site='A162'
new_seed=726182
arms=('no_exclusion','exclude_n151_n182_neighborhood')

def put(path,data):
    path.write_text(json.dumps(data,indent=2)+'\n')

def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

anchors=set(base['patch']['anchors_uniprot'])
cursor=PDBParser(QUIET=True)
near={151,182}
support={}
for protonate in sorted((alt/'conformers').glob('*.pdb')):
    m=cursor.get_structure(protonate.stem,protonate)[0]['A']
    nd=[m[k-20]['ND2'].coord for k in (151,182)]
    contacts={}
    for r in m:
        ui=r.id[1]+20
        d=float(cdist(nd,[a.coord for a in r if a.element not in ('H','D')]).min())
        if d<=5.5:
            contacts[ui]=d
            if ui not in anchors:
                near.add(ui)
    support[protonate.stem]=contacts
assert not near & anchors and {151,182}<=near
arm_source_hash=sha(arm_source)
by_arm={}
for arm in arms:
    arm_dir=work/arm
    arm_dir.mkdir(exist_ok=True)
    condition={'id':'A','binding':','.join(str(i-20) for i in sorted(anchors))}
    if arm==arms[1]:
        condition['not_binding']=','.join(str(i-20) for i in sorted(near))
    spec={'entities':[{'protein':{'id':'D','sequence':'77..77'}},
        {'file':{'path':str(arm_source),'include':[{'chain':{'id':'A'}}],
                 'binding_types':[{'chain':condition}],'structure_groups':'all'}}]}
    put(arm_dir/'design.yaml',spec)
    main=cmd_previous.copy()
    main[3]=str(arm_dir/'design.yaml')
    main[main.index('--num_designs')+1]='1'
    main[main.index('--output')+1]=str(arm_dir/'raw')
    main=main[:main.index('--steps')]+['--steps','design','--no_subprocess']
    seed_code="import sys; from pytorch_lightning import seed_everything; seed_everything(int(sys.argv.pop(1)), workers=True); from boltzgen.cli.boltzgen import main; main()"
    run=[main[0],'-c',seed_code,str(new_seed),*main[2:]]
    check=cmd_previous[:2]+['check',str(arm_dir/'design.yaml'),'--output',str(arm_dir/'input-check'),
                     '--cache',cmd_previous[cmd_previous.index('--cache')+1]]
    by_arm[arm]={'run':run,'check':check,'source':str(arm_source),'source_sha256':arm_source_hash,
                 'patch_condition':condition}
    env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4',HF_HUB_OFFLINE='1',
             PYTHONDONTWRITEBYTECODE='1',PYTHONPATH=str(Path(main[1]).parents[1]/'lib/python3.12/site-packages'))
    with (arm_dir/'check.log').open('w') as log:
        subprocess.run(check,cwd=arm_dir,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    raw=arm_dir/'input-check/design.cif'
    assert raw.stat().st_size>0
    with (arm_dir/'launch-args-check.log').open('w') as log:
        help_cmd=run[:5]+['--help']
        subprocess.run(help_cmd,cwd=arm_dir,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    assert '--no_subprocess' in (arm_dir/'launch-args-check.log').read_text()
put(work/'paired-command.json',by_arm)
base.update({'source_conditions':{a:'lead62' for a in arms},'arms':list(arms),
    'diffusion_seed':new_seed,'samples_per_arm':1,'generation_method':'seeded local BoltzGen + at most one SolubleMPNN sequence per passing arm',
    'conditioning_contrast':'N151/N182 proximal residue not_binding labels only',
    'neighborhood_rule':'local target heavy atom within 5.5 Å of any N151/N182 ND2 in at least one of four archived full-target conformers, exclude positives',
    'protected_patch_uniprot':sorted(near),'N182_proximity_masks':support,
    'n182_occupancy_is_unconfirmed':True,'paired_seed_scope':'in-process Lightning RNG reset, a single draw per arm can suggest a mechanism and cannot establish rate',
    'refuses_automatic_reruns':True,'max_designs':2,'positive_control_complex':'il7_long_design_7_1'})
put(work/'alternate-preregister.json',base)
(work/'surface-audit.json').write_bytes((alt/'surface-audit.json').read_bytes())
(work/'finish.py').write_bytes((alt/'finish.py').read_bytes())
print(json.dumps({'arms':arms,'tested_anchor_groups':base['patch']['contact_clusters'],
                  'N182_exclusion_uniprot':sorted(near),'paired_seed':new_seed,
                  'panel_generated_after_geometry':True,'input_checks':{a:str(work/a/'check.log') for a in arms}}))


from pathlib import Path
import json
import re
import subprocess
import sys
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist

route=Path(sys.argv[1]).resolve()
round_root=route.parents[1]
project=round_root.parents[1]
template=project/'evaluations/il7ra-holdout-20261125/risk/il7_long_design_7_1/graft54.py'
metadata=project/'evaluations/two-track-motif-epitope-20261125/IL7RA/alt-audit.json'
seeds=json.loads((round_root/'preregister.json').read_text())['holdout_seeds']
decisions=json.loads((route/'decisions.json').read_text())
confirmed_file=route/'alternate-qualified-filtered.json'
ids=json.loads(confirmed_file.read_text()) if confirmed_file.exists() else [x['id'] for x in decisions['qualified']]
asparagines=json.loads(metadata.read_text())['protected_glyco_positions_uniprot']
out=route/'supplemental-properties'
out.mkdir(exist_ok=True)
parser=PDBParser(QUIET=True)
checks=[]

def graft(seed_source,ui,subdir):
    code=template.read_text()
    code=code.replace("out=r/'ESM54-N182'","out=r/'glycan'").replace('for seed in [54]:',f'for seed in {seeds!r}:')
    code=re.sub(r'(?m)^ f=Path\(.*$', ' f=Path('+repr(seed_source)+'[seed])',code)
    code=code.replace('len(b) in (91,93)','40<=len(b)<=100').replace('site=list(t)[161]',f'site=list(t)[{ui-21}]')
    code=code.replace("f'seed{seed}-N182.pdb'",f"f'seed{{seed}}-N{ui}.pdb'")
    subdir.mkdir(parents=True,exist_ok=True)
    script=subdir/'graft.py'
    script.write_text(code)
    with (subdir/'graft.log').open('w') as handle:
        subprocess.run([sys.executable,'-Bu',str(script)],cwd=subdir,stdout=handle,stderr=subprocess.STDOUT,check=True)
    return json.loads((subdir/'glycan/summary.json').read_text())

for cid in ids:
    source_by_seed={seed:str(route/'inference'/f'seed{seed}'/cid/'model.pdb') for seed in seeds}
    screen={}
    for seed,path in source_by_seed.items():
        m=parser.get_structure(cid,path)[0]
        t,b=m['A'],m['D']
        x=np.array([a.coord for a in b.get_atoms() if a.element not in ('H','D')])
        att={str(g):float(cdist([t[g-20]['ND2'].coord],x).min()) for g in asparagines}
        tag=float(cdist([t[219]['C'].coord],x).min())
        screen[seed]={'glycan_attachment_A':att,'C_term_clear_A':tag,
                      'His6_contour_reference_A':22.8,'external_linker_known':False}
    nearby={182}|{int(ui) for s in screen.values() for ui,d in s['glycan_attachment_A'].items() if d<14}
    checked_sites={ui:graft(source_by_seed,ui,out/cid/f'N{ui}') for ui in sorted(nearby)}
    checks.append({'id':cid,'seed_screen':screen,'glycan_probes':checked_sites,
                   'interpretation':'3DI3 proximal di-GlcNAc static geometry and C-terminal attachment distance; occupancy, full glycoforms and flexible linker trajectories are experimental uncertainties',
                   'all_individual_glycan_probes_compatible':all(x['target_and_binder_compatible']>0 for r in checked_sites.values() for x in r)})
(out/'summary.json').write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps({'qualified_records_screened':len(checks),'seed_count':len(seeds)}))


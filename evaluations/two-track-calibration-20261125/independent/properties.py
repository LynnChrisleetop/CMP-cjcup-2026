import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis

run=Path(__file__).resolve().parent
evaluation=run.parents[1]
target=sys.argv[1]
folder=run/target
diagnostic=run.parent/'diagnostics/archive-diagnostics.py'
helpers={'__file__':str(diagnostic)}
exec(compile(diagnostic.read_text().split('\nif __name__',1)[0],str(diagnostic),'exec'),helpers)
parser=PDBParser(QUIET=True)
stage=json.loads((folder/'stage-counts.json').read_text())
nominees={x['id']:x for x in json.loads((folder/'nominees.json').read_text())}
required=stage['properties_review_required']
root=folder/'properties'
root.mkdir(exist_ok=True)
if not required:
    (root/'summary.json').write_text('[]\n')
    sys.exit(0)
plan=json.loads((folder/'validation-protocol.json').read_text())
seeds=[plan['screen'],*plan['holdouts']]
baseline={'TL1A':'tl_prospective_fixed_2','IL7RA':'il7_long_design_7_1'}[target]
scored=[]
for cid in required:
    row=nominees[cid]
    seq=row['sequence']
    w=root/cid
    w.mkdir(exist_ok=True)
    raw={s:(folder/f'seed{s}'/cid/'model.pdb').resolve() for s in seeds}
    for f in raw.values():
        assert f.is_file()
    if target=='TL1A':
        tpl=evaluation/'tl1a-rfd4-comparison-20261125/fixed_2'
        code=(tpl/'graft.py').read_text().replace('[46,54]',repr(seeds))
        code=re.sub(r'(?m)^    source=Path\(.*$', '    source=Path('+repr({s:str(f) for s,f in raw.items()})+'[seed])',code)
        for k in ('4BYH','3SGK','5FJI','6ZR4'):
            dest=w/(k+'.pdb')
            if not dest.exists():dest.symlink_to((tpl/dest.name).resolve())
    else:
        tpl=evaluation/'il7ra-holdout-20261125/risk/il7_long_design_7_1/graft54.py'
        code=tpl.read_text().replace("out=r/'ESM54-N182'","out=r/'N182'").replace('for seed in [54]:',f'for seed in {seeds!r}:')
        code=re.sub(r'(?m)^ f=Path\(.*$', ' f=Path('+repr({s:str(f) for s,f in raw.items()})+'[seed])',code)
        code=code.replace("len(b) in (91,93)","40<=len(b)<=100")
    (w/'graft.py').write_text(code)
    with (w/'graft.log').open('w') as stream:
        subprocess.run([sys.executable,str(w/'graft.py')],cwd=w,stdout=stream,stderr=subprocess.STDOUT,check=True)
    checks=[]
    for s in seeds:
        design=parser.get_structure('design',raw[s])[0]
        lead=parser.get_structure('lead',folder/f'seed{s}'/baseline/'model.pdb')[0]
        metric=helpers['model_geometry'](design,'heavy')
        control=helpers['model_geometry'](lead,'heavy')
        a=helpers['sasa'](design)[0]
        b=helpers['sasa'](lead)[0]
        if target=='TL1A':
            out=w/f'expanded-seed{s}-joint.json'
            p=json.loads(out.read_text()) if out.exists() else {}
            glycan_ok=set(p.get('representatives',{}))==set('ABC') and (
             all(v['binder_clashes']==v['target_clashes']==0 for v in p['representatives'].values()))
            tags={}
        else:
            out=w/'N182/summary.json'
            p=next(z for z in json.loads(out.read_text()) if z['seed']==s)
            glycan_ok=p['target_and_binder_compatible']>0
            c=list(design['A'])[-1]['C'].coord
            dist=min(np.linalg.norm(x.coord-c) for x in design['D'].get_atoms() if x.element not in ('H','D'))
            tags=dict(C_terminal_to_binder_A=float(dist),tag_distance_is_proxy=True)
        checks.append(dict(seed=s,candidate_surface=a,lead_surface=b,geometry=metric,lead_geometry=control,
                           target_glycan_compatible=glycan_ok,glycan_summary=p,**tags))
    initial=ProteinAnalysis(seq)
    scored.append(dict(candidate=cid,checks=checks,all_glycans_compatible=all(x['target_glycan_compatible'] for x in checks),
         net_charge_at_pH7=initial.charge_at_pH(7),calculated_instability=initial.instability_index(),
         binder_glycosylation_sequons=[m.start()+1 for m in re.finditer('N[^P][ST]',seq)],
         cysteine_count=seq.count('C'),draft_eligible_after_novelty=all(x['target_glycan_compatible'] for x in checks),
         specimen_glycoform_unverified=True))
(root/'summary.json').write_text(json.dumps(scored,indent=2)+'\n')

from pathlib import Path
import json
import re
import subprocess
import sys

from Bio.SeqUtils.ProtParam import ProteinAnalysis
import numpy as np
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
project=work.parents[2]
prior=project/'evaluations/two-track-calibration-20261125/IL7RA-surface'
sys.path.insert(0,str(prior))
import review

audit=json.loads((work/'alt-audit.json').read_text())
known=[set(x) for x in audit['archived_footprints_uniprot'].values()]
anchor_set=set(audit['anchors_uniprot'])
old_report=json.loads((work/'property-review/family-property-recheck.json').read_text())
hydro_envelope=max(x['hydrophobic']['hydrophobic_SASA_pct'] for x in old_report['measures'])
patch_envelope=max(x['hydrophobic']['largest_patch_A2'] for x in old_report['measures'])
expected={x['id']:x['sequence'] for x in json.loads((work/'panel.json').read_text())}
inference=work/'inference'
d=json.loads((work/'decisions.json').read_text())
qualified={x['id'] for x in d['qualified']}
holds=set(json.loads((work.parent/'preregister.json').read_text())['holdout_seeds'])
assert len(holds)==2

def graft_site(path,seed,uniprot,where):
    if uniprot==182:
        return review.graft(path,seed,where)
    target=project/'evaluations/il7ra-holdout-20261125/risk/il7_long_design_7_1/graft54.py'
    code=target.read_text()
    edits=[
        ("out=r/'ESM54-N182';out.mkdir(exist_ok=True)", "out=r/'glycan';out.mkdir(exist_ok=True)"),
        (' assert len(t)==219 and len(b) in (91,93)',' assert len(t)==219 and 40<=len(b)<=100'),
        (' site=list(t)[161]', f' site=list(t)[{uniprot-21}]'),
        ("f'seed{seed}-N182.pdb'", "f'seed{seed}-N"+str(uniprot)+".pdb'"),
    ]
    for before,after in edits:
        assert before in code,before
        code=code.replace(before,after,1)
    code,n=re.subn(r'(?m)^for seed in \[54\]:\n f=Path\(.+\)$',
                   lambda _:f'for seed in [{seed}]:\n f=Path({str(path)!r})',code)
    assert n==1
    where.mkdir(parents=True,exist_ok=True)
    script=where/'graft.py'
    script.write_text(code)
    with (where/'graft.log').open('w') as log:
        subprocess.run([sys.executable,str(script)],cwd=where,check=True,stdout=log,stderr=subprocess.STDOUT)
    row=json.loads((where/'glycan/summary.json').read_text())[0]
    assert row['seed']==seed
    return row

screen=[]
for observation in d['observations']:
    cid,seed=observation.get('candidate'),observation['seed']
    if cid not in expected:
        continue
    folder=inference/f'seed{seed}'/cid
    model,metrics,_=review.read_result(folder,expected,cid)
    heavy=review.xyz(model['D'].get_atoms())
    t=model['A']
    sites={r.id[1]+20 for r in t if cdist(review.xyz(r.get_atoms()),heavy).min() <=4.5}
    gl={p:float(cdist([t[p-20]['ND2'].coord],heavy).min()) for p in audit['protected_glyco_positions_uniprot']}
    poses={}
    if cid in qualified and seed in holds:
        for p in sorted(k for k,v in gl.items() if v<=14 or k==182):
            target_path=work/'property-review'/'alternate-glycans'/f'seed{seed}'/cid/f'N{p}'
            poses[p]=graft_site(folder/'model.pdb',seed,p,target_path)
    footprint=max(len(sites&k)/max(1,len(sites|k)) for k in known)
    charged=ProteinAnalysis(expected[cid])
    new=dict(candidate=cid,seed=seed,Ipsae_min=metrics['ipsae_min'],relaxed_nothing=True,
             targeted_anchor_hits=sorted(sites&anchor_set),new_epitope_uniprot=sorted(sites),
             max_existing_footprint_Jaccard=footprint,
             alternate_face_ok=len(sites&anchor_set)>=2 and footprint<=.20,
             no_raw_hard_overlaps=not metrics['hard_clashes'],
             glycan_attachment_min_A=gl,glycan_probe_ensemble=poses,
             glyco_proximity_screen_A=14,
             C_terminal_attachment_proxy_A=metrics['target_C_terminal_distance_proxy_A'],
             charge_at_pH7_4=charged.charge_at_pH(7.4),
             hydrophobic_SASA_pct=metrics['hydrophobic_SASA_pct'],
             largest_hydrophobic_patch_A2=metrics['largest_patch_A2'],
             property_warning=[k for k,v in [('above_family_hydrophobic_SASA',metrics['hydrophobic_SASA_pct']>hydro_envelope),
                                        ('above_family_largest_hydrophobic_patch',metrics['largest_patch_A2']>patch_envelope),
                                        ('tail_clearance_inside_simple_6His_extended_contour',metrics['target_C_terminal_distance_proxy_A']<22.8)] if v])
    screen.append(new)

advice={}
for cid in sorted(qualified):
    rows=[x for x in screen if x['candidate']==cid and x['seed'] in holds]
    prerequisites=set(x['seed'] for x in rows)==holds and all(x['alternate_face_ok'] and
        x['no_raw_hard_overlaps'] and x['glycan_probe_ensemble'] and
        all(y['target_and_binder_compatible']>0 for y in x['glycan_probe_ensemble'].values()) for x in rows)
    warnings=sorted({v for x in rows for v in x['property_warning']})
    advice[cid]=dict(supports_alternate_face_and_glycan_geometry=prerequisites,
                     flags_for_local_registration_review=warnings,
                     official_novelty='unverified',
                     draft_advancement_requires_coordinator_review=True)
report=dict(track='IL7RA',secondary_review=advice,measurements=screen,
            note='Raw inference models; glycan graft compatibility is a proximal steric proxy and no assay glycoform or tag linker occupancy is assumed.')
(work/'property-review/alternate-full-review.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(dict(review_count=len(screen),qualified=advice)))

from itertools import permutations
from pathlib import Path
import json,sys
import numpy as np
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parents[1]/'two-track-surface-direction-20261126'))
import common as c
plan=c.read(work/'archive-plan.json')
archive=c.read(work/'archive-audit.json')
entry=next(x for x in plan['candidates'] if x['lane']=='independent')
base_sources={
    'alt80_design_3_0':next(x['source']+'/model.pdb' for x in archive['archived_models'] if x['id']=='alt80_design_3_0' and x['seed']==46),
    'tl_prospective_fixed_2':next(x['source']+'/model.pdb' for x in archive['archived_models'] if x['id']=='tl_prospective_fixed_2' and x['seed']==64),
    'tl_dualmotif69_2_variant1_tail72':'evaluations/two-track-clash-pose-20261126/TL1A/inference/seed78/tl_dualmotif69_2_variant1_tail72/model.pdb',
}
def read(i,source,chain):
    return c.design_coordinates(dict(id=i,source=str(c.project/source),binder_chain=chain),'TL1A')
candidate=read(entry['id'],entry['source'],entry['binder_chain'])
def compare(ref,test):
    same=[]
    for perm in permutations('ABC'):
        r=[];t=[];x=set();y=set()
        for label,other in zip('ABC',perm):
            a,b=ref[label],test[other]
            observed=np.isfinite(a).all(1)&np.isfinite(b).all(1)
            core=np.flatnonzero(observed & (np.arange(len(observed))>=16))
            r.append(a[core]);t.append(b[core])
            expected_contacts=np.flatnonzero(observed & (cdist(a,ref['D'])<8.).any(axis=1))
            test_contacts=np.flatnonzero(observed & (cdist(b,test['D'])<8.).any(axis=1))
            x.update((label,int(n)) for n in expected_contacts)
            y.update((label,int(n)) for n in test_contacts)
        _,_,rmsd=c.geometry.fit(np.concatenate(t),np.concatenate(r))
        same.append(dict(chain_map=''.join(perm),core_rmsd_A=rmsd,contact_jaccard=len(x&y)/max(1,len(x|y)),
                         shared=len(x&y),archive_contact_residues=len(y),reference_contact_residues=len(x)))
    credible=[d for d in same if d['core_rmsd_A']<=3.]
    return dict(plausible_maps=credible, maximum_jaccard=max((d['contact_jaccard'] for d in credible),default=None),
                binder_backbone_alignment=c.geometry.similarity(ref['D'],test['D']))
report={ident:compare(read(ident,source,'D'),candidate) for ident,source in base_sources.items()}
c.dump(work/'archive-family-audit.json',report)
for ident,summary in report.items():print(ident,summary['maximum_jaccard'],summary['binder_backbone_alignment'])

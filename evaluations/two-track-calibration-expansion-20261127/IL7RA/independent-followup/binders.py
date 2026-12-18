from pathlib import Path
import json,numpy as np
import common as c
from portfolio_geometry import audit
r=Path(__file__).resolve().parent
config=c.read(r/'generation-inputs.json')['preregister']
panel=c.read(r/'panel.json')
folds=c.read(r/'monomer/results.json')
lead='il7_long_design_7_1'
existing=c.read(r.parents[1]/'two-track-calibration-20261125/IL7RA-surface/panel.json')
passed=[q for q in panel if folds[q['id']]['passed']]
arms=('soluble_mpnn','ligand_mpnn')
def key(x):return (-folds[x['id']]['plddt'],folds[x['id']]['design_CA_RMSD_A'],x['id'])
shares=[bb for bb in ('cp79','lead') if all(any(q['backbone']==bb and q['arm']==arm for q in passed) for arm in arms)]
active=[]
if shares:
    primary=shares[0]
    active=[min((q for q in passed if q['backbone']==primary and q['arm']==arm),key=key) for arm in arms]
else:
    for arm in arms:
        values=[q for q in passed if q['arm']==arm]
        if values:active.append(min(values,key=key))
c.dump(r/'comparability.json',dict(shared_backbone=shares[0] if shares else None,
    one_representative_per_arm=[dict(id=q['id'],backbone=q['backbone'],arm=q['arm']) for q in active],
    native_arm_scores_used=False,rank='ESMFold2 monomer pLDDT then CA RMSD'))
assert len(active)<=2
c.dump(r/'screen-nominees.json',[a['id'] for a in active])
if not active:
    c.dump(r/'decisions.json',{'track':'IL7RA','qualified':[],'reason':'no geometry and fold nominee'})
    raise SystemExit(0)
c.publish_inputs('IL7RA',r,{lead:existing[lead],**{q['id']:q['sequence'] for q in active}})
c.dump(r/'blind-config.json',dict(**config,profile=c.profiles['profiles'][config['protocol']],baseline_id=lead,
    target_msa_sha256=c.sha(r/'inference/inputs/target.a3m'),predictor_sha256=c.sha(r/'inference/predict.py'),
    checkpoint_config_sha256=c.profiles['checkpoint_config_sha256'],runtime_commit=c.profiles['runtime_commit'],templates=False,binder_msa='query only',samples=1))
records=[]
for seed in config['seeds']:
    if not active:break
    result=c.run(seed,[lead,*[q['id'] for q in active]],'IL7RA',r,config['protocol'])
    ref=result[lead][0]
    records.append(dict(ref,role='matched positive control'))
    keep=[]
    for item in active:
        cid=item['id']
        d,coords=result[cid]
        predicted=r/'inference'/f'seed{seed}'/cid/'model.pdb'
        physical=audit(predicted,'D',item['groups'],item['alignment_core_uniprot'])
        ref_pose=c.design_coordinates(item,'IL7RA')
        p=c.design_pose(ref_pose,coords,'IL7RA',np.array(item['alignment_core_uniprot'])-21)
        q=dict(d,aligned_pose=p,inverse_arm=item['arm'],backbone=item['backbone'],absolute_threshold=config['absolute_ipSAE_min'],
               compared_with_7_1=ref['scores']['AD_min'],relative_to_7_1=d['scores']['AD_min']-ref['scores']['AD_min'],
               physical=physical)
        raw=physical['probe_frames']['raw']
        q['passed']=d['scores']['AD_min']>=config['absolute_ipSAE_min'] and p['passed'] and d['hard_overlaps']==0 and raw['both_groups'] and len(raw['hits'])>=3 and physical['raw_hard_overlaps']==0 and physical['dual_glycan_pass']
        records.append(q)
        if q['passed']:keep.append(item)
    c.dump(r/'model-records.json',records)
    active=keep
c.dump(r/'decisions.json',dict(track='IL7RA',qualified=[dict(id=a['id'],lanes=['lead_family_if' if a['backbone']=='lead' else 'independent_if']) for a in active],property_seeds=config['seeds'][1:],novelty_draft_version='20261126_v13'))

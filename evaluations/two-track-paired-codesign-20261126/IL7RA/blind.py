from pathlib import Path
import sys
import numpy as np
import common as c
from geometry import audit
r=Path(__file__).resolve().parent
policy=c.read(r/'geometry-policy.json')['blind']
allowed=c.read(r/'panel.json')
monomer=c.read(r/'monomer/results.json')
lead='il7_long_design_7_1'
rr=c.read(r.parents[1]/'two-track-surface-direction-20261126/IL7RA/fixed-tangent/inference/inputs/sequences.json')
eligible=[]
for i in sorted(allowed,key=lambda x:-monomer[x['id']]['plddt']):
    if not monomer[i['id']]['passed']:
        continue
    if any(len(set(i['footprint'])&set(j['footprint']))/max(1,len(set(i['footprint'])|set(j['footprint'])))>.2 for j in eligible):
        continue
    eligible.append(i)
    if len(eligible)==policy['max_nominees']:break
c.dump(r/'monomer-gate.json',dict(total=len(allowed),pass_n=sum(monomer[i['id']]['passed'] for i in allowed),selected=[i['id'] for i in eligible]))
if not eligible:sys.exit(0)
sequences={lead:rr[lead],**{i['id']:i['sequence'] for i in eligible}}
c.publish_inputs('IL7RA',r,sequences)
c.dump(r/'blind-config.json',dict(target='IL7RA',control=lead,protocol=policy['protocol'],
    policy=policy,profile=c.profiles['profiles'][policy['protocol']],
    runtime_commit=c.profiles['runtime_commit'],checkpoint_config_sha256=c.profiles['checkpoint_config_sha256'],
    target_msa_sha256=c.sha(r/'inference/inputs/target.a3m'),target_fasta_sha256=c.sha(r/'inference/inputs/target.fasta'),
    predictor_sha256=c.sha(r/'inference/predict.py'),templates=False,initial_guess=False,binder_msa='query only',samples=1))
records=[]
active=eligible
for seed in [policy['screen_seed'],*policy['holdout_seeds']]:
    if not active:break
    ids=[lead,*[entry['id'] for entry in active]]
    results=c.run(seed,ids,'IL7RA',r,policy['protocol'])
    lead_record,_=results[lead]
    records.append(dict(**lead_record,role='matched positive control'))
    keep=[]
    for entry in active:
        cid=entry['id']
        record,coords=results[cid]
        p=r/'inference'/f'seed{seed}'/cid/'model.pdb'
        g=audit(p,'D',c.read(Path(entry['design_plan'])))
        ref=c.design_coordinates(entry,'IL7RA')
        pose=c.design_pose(ref,coords,'IL7RA',np.array(entry['alignment_core_uniprot'])-21)
        threshold=max(policy['min_ipSAE_min'],lead_record['scores']['AD_min']-policy['max_gap_vs_paired_7_1'])
        gate=bool(pose['passed'] and record['scores']['AD_min']>=threshold and record['hard_overlaps']==0 and g['passed'])
        records.append(dict(**record,comparison_threshold=threshold,matched_7_1=lead_record['scores']['AD_min'],
                               candidate_id=cid,design_pose=pose,independent_geometry=g,passed=gate))
        if gate:keep.append(entry)
    active=keep
    c.dump(r/'blind-paired-summary.json',records)
c.dump(r/'independent-finalists.json',active)
c.dump(r/'decisions.json',dict(track='IL7RA',qualified=[dict(id=i['id'],lanes=['independent']) for i in active],property_seeds=policy['holdout_seeds'],novelty_draft_version='20261126_v12'))

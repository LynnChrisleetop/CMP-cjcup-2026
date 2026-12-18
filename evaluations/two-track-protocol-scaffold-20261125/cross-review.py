import csv
import json
from pathlib import Path

import common as c

root=c.root
parent,a53n,followup=c.plan['crossover_candidate_ids']
seeds=c.plan['crossover_seeds']
profiles=c.plan['crossover_profiles']
observations=[]
panels={}
for profile in profiles:
    work=root/'crossover'/profile
    assert c.read(work/'state.json')['stage']=='complete'
    source=c.read(work/'matrix.json')
    assert [batch['seed'] for batch in source]==seeds
    seqs=c.read(work/'inference/inputs/sequences.json')
    panels[profile]={}
    for batch in source:
        seed=batch['seed']
        rows={row['record']['id']:row for row in batch['observations']}
        assert set(rows)=={parent,a53n,followup}
        panels[profile][seed]=rows
        for cid,row in rows.items():
            record=row['record']
            source=c.evaluations/record['source']
            checked,_=c.observation(source,'TL1A',cid,seed,profile,seqs[cid])
            assert checked==record,(source,cid)
            raw=c.read(source/'result.json')
            obs=dict(profile=profile,seed=seed,candidate=cid,**record['scores'],
                **{f'delta_{k}':v for k,v in row['delta'].items()},
                legacy_producer_best_direction_max_10A=raw['ipSAE']['10'],
                original_hard_clashes=record['hard_overlaps'],
                clash_details=json.dumps(row['geometry']['collisions']),
                hydrophobic_pct=row['geometry']['hydrophobic_pct'],
                hydrophobic_delta_pp=row['geometry']['hydrophobic_pct']-rows[parent]['geometry']['hydrophobic_pct'],
                largest_patch_A2=row['geometry']['patch_A2'],
                largest_patch_delta_A2=row['geometry']['patch_A2']-rows[parent]['geometry']['patch_A2'],
                matched_binder_rmsd_A=row['pose_to_matched_parent']['binder_rmsd_A'],
                matched_contact_jaccard=row['pose_to_matched_parent']['jaccard'],
                matched_pose_pass=row['pose_to_matched_parent']['passed'],
                historical_binder_rmsd_A=row['pose_to_historical']['binder_rmsd_A'],
                historical_contact_jaccard=row['pose_to_historical']['jaccard'],
                historical_pose_pass=row['pose_to_historical']['passed'],
                source=record['source'])
            observations.append(obs)
assert len(observations)==12
dest=root/'crossover'
with (dest/'matrix.tsv').open('w',newline='') as stream:
    out=csv.DictWriter(stream,fieldnames=list(observations[0]),delimiter='\t')
    out.writeheader()
    out.writerows(observations)

paper=[r for r in observations if r['profile']=='paper_schedule' and r['candidate']==a53n]
recurrent=any(any(a['binder_residue']=='ARG31' and a['binder_atom']=='NH1'
                  and a['target_residue']=='TYR117' and a['target_atom']=='OH'
                  for a in json.loads(r['clash_details'])) for r in paper)
paper_ok=[dict(seed=r['seed'],clashes=r['original_hard_clashes'],
               pose_ok=r['historical_pose_pass'] and r['matched_pose_pass'],
               hydrophobic_benefit=r['hydrophobic_delta_pp']<0,
               patch_not_larger=r['largest_patch_delta_A2']<=0,
               delta_acceptable=min(r[f'delta_{k}'] for k in ('best_pair_min','worst_pair_min','merged_min'))>=-0.02)
          for r in paper]
eligible=all(all(v for k,v in r.items() if k not in ('seed','clashes')) and r['clashes']==0 for r in paper_ok)
a_status='qualified_for_property_preflight' if eligible else 'internal_reserve' if recurrent else 'conditional_property_backup'
a53n_all=[row for row in observations if row['candidate']==a53n]
both_history_property_scores_within_tolerance=all(
    min(row['delta_best_pair_min'],row['delta_worst_pair_min'],row['delta_merged_min'])
    >=-c.plan['score_tolerance_each_holdout'] for row in a53n_all if row['profile']=='history'
)
priority_gate=all(row['original_hard_clashes']==0 and row['matched_pose_pass'] and row['historical_pose_pass']
                  and row['delta_best_pair_min']>=c.plan['gain_each_holdout']
                  and min(row['delta_worst_pair_min'],row['delta_merged_min'])>=-c.plan['score_tolerance_each_holdout']
                  for row in a53n_all)
matched_models=[]
for cid in (parent,a53n,followup):
    for seed in seeds:
        matched={profile:panels[profile][seed][cid]['record'] for profile in profiles}
        coords={}
        for profile,record in matched.items():
            model=c.load_model(c.evaluations/record['source']/'model.pdb')
            coords[profile]={chain.id:c.geometry.ca(chain) for chain in model}
        matched_models.append(dict(candidate=cid,seed=seed,
            history_minus_paper=c.score_deltas(matched['history'],matched['paper_schedule']),
            cross_profile_pose=c.design_pose(coords['paper_schedule'],coords['history'],'TL1A')))
c.dump(dest/'matched-profile-geometry.json',matched_models)
events=[]
for cid in [a53n,followup]:
    for seed in seeds:
        profile_delta={profile:panels[profile][seed][cid]['delta'] for profile in profiles}
        signs=[profile_delta[p]['best_pair_min'] for p in profiles]
        events.append(dict(candidate=cid,seed=seed,profile_delta=profile_delta,rank_reversal=signs[0]*signs[1]<0))
c.dump(dest/'decision.json',dict(stage='complete',n_predictions=len(observations),
    a53n=dict(id=a53n,role=a_status,prior_reported_arg31_tyr117_distance_A=0.6418804679685718,
              hard_collision_reappeared=recurrent,paper_holds=paper_ok,
              needs_geometry_condition=not eligible,
              both_history_property_scores_within_tolerance=both_history_property_scores_within_tolerance),
    profile_pairs=events,score_names={'legacy_producer_best_direction_max_10A':'diagnostic legacy field',
    'best_pair_min':'used for local selection'},
    score_priority_gate_all_cells=priority_gate,new_priority=a53n if priority_gate and eligible else None,
    official_protocol_confirmed=False))
if eligible:
    paper_work=dest/'paper_schedule'
    c.dump(paper_work/'decisions.json',dict(track='TL1A',property_seeds=seeds,novelty_draft_version='20261125_v07',qualified=[dict(id=a53n,lanes=['property'])]))
print(json.dumps(dict(a53n_role=a_status,rank_reversals=sum(e['rank_reversal'] for e in events),prediction_count=len(observations))))

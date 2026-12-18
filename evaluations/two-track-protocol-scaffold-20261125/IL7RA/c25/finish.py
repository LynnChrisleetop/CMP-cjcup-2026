from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parents[1]))
import common as c

def put(name,value):
    c.dump(work/name,value)

def preregister():
    row,=c.read(work/'panel.json')
    put('ledger-proposals.json',[dict(row,geometry_pass=True,rejection_reasons=[])])
    put('formal-independent-gate.json',{'reference_control':'il7_long_design_7_1',
         'candidate_seedwise_min':c.plan['rules']['independent_primary_min']['IL7RA'],
         'maximum_pairwise_loss':c.plan['rules']['independent_parent_max_loss'],
         'holdout_seeds':c.plan['holdout_seeds'],'comparison':'same-seed primary ESMFold2',
         'additional_requirements':'geometry repeatability, both directions, explicit glycan/tag and local novelty',
         'paired_c25_mechanism_and_formal_shortlist_are_distinct':True})
    previous=c.evaluations/'two-track-motif-epitope-20261125'/'IL7RA'
    put('preserved-controls.json',{'7_1':'il7_long_design_7_1','f847':'il7_independent_surface_f847376e8d',
        'archived_paired_property_review':str(previous/'property-review/family-property-recheck.json'),
        'prior_model_records':str(previous/'model-records.json'),'current_route_effect':'c25 test anchored to its own parent; 7_1 used for same-seed calibration'})

def finish():
    records=c.read(work/'decisions.json')
    prepared=c.read(work/'single-factor-preregister.json')
    metadata=c.read(work/'formal-independent-gate.json')
    archive=c.read(work/'archive-contact-diagnostics.json')
    record=next(x for x in archive['candidates'] if x['id']==prepared['parent'])
    edge=[(x['target_uniprot'],x['binder_position']) for x in record['contact_partitions']['lost']['pairs']
          if 211<=x['target_uniprot']<=213 and 79<=x['binder_position']<=80]
    assert len(edge)==3
    key=c.read(work/'panel.json')[0]['id']
    ids=[key,prepared['parent'],prepared['positive_control']]
    seed_rows=[]
    models=c.read(work/'model-records.json') if (work/'model-records.json').is_file() else []
    for seed in records['ran_seeds']:
        rows={}
        for cid in ids:
            meta=next(x for x in models if x['id']==cid and x['seed']==seed)
            loc=work/'inference'/f'seed{seed}'/cid
            target=c.load_model(loc/'model.pdb')
            assert len(target['A'])==219
            metrics={'minimum_direction_score':meta['scores']['best_pair_min'],
                     'directional_scores':{name:meta['scores'][name] for name in ('A_to_D','D_to_A')},
                     'all_contact_PAE':meta['contact_PAE']}
            if cid in ids[:2]:
                pae=np.load(loc/'confidence-native.npz')['pae_angstrom']
                assert pae.shape==(299,299)
                one=[]
                for ti,bi in edge:
                    dist=np.linalg.norm(target['A'][ti-20]['CA'].coord-target['D'][bi]['CA'].coord)
                    one.append({'target_uniprot':ti,'binder_position':bi,'ca_A':float(dist),'recovered':bool(dist<8),
                                'A_to_D':float(pae[ti-21,218+bi]),'D_to_A':float(pae[218+bi,ti-21])})
                metrics['locked_edge_pairs']=one
                metrics['locked_edge_contact_count']=sum(p['recovered'] for p in one)
                metrics['locked_edge_median_PAE_A']={k:float(np.median([p[k] for p in one])) for k in ('A_to_D','D_to_A')}
            rows[cid]=metrics
        var=rows[key]
        parent=rows[prepared['parent']]
        lead=rows[prepared['positive_control']]
        obs=next(x for x in records['observations'] if x['seed']==seed and x['candidate']==key)
        delta=var['minimum_direction_score']-parent['minimum_direction_score']
        delta_pae={k:var['locked_edge_median_PAE_A'][k]-parent['locked_edge_median_PAE_A'][k] for k in ('A_to_D','D_to_A')}
        formal_floor=max(metadata['candidate_seedwise_min'],lead['minimum_direction_score']-metadata['maximum_pairwise_loss'])
        stable=obs['pose_to_source']['passed'] and (not obs['pose_to_screen'] or obs['pose_to_screen']['passed']) and not obs['hard_overlaps']
        seed_rows.append({'seed':seed,'models':rows,'paired_delta_ipSAE_min':delta,'delta_locked_edge_PAE_A':delta_pae,
             'locked_edge_increased_recovery':var['locked_edge_contact_count']>parent['locked_edge_contact_count'],
             'pose_stable':stable,'formal_floor':formal_floor,'formal_floor_pass':var['minimum_direction_score']>=formal_floor and stable})
    passes=all(any(x['seed']==p and x['formal_floor_pass'] for x in seed_rows) for p in metadata['holdout_seeds'])
    prereg=c.read(work/'single-factor-preregister.json')
    puts={'candidate':key,'parent':prepared['parent'],'control':prepared['positive_control'],'locked_edge':edge,
          'hypothesis':prereg['hypothesis'],'runs':seed_rows,'both_formal_holdouts_passed':passes,
          'pilot_outcome':('no_monomer_nomination' if not seed_rows else 'paired_screen_only' if len(seed_rows)==1 else 'paired_holdout_sampled'),
          'scheduled_cofolds':records['ran_seeds'],'common_qualified':records['qualified']}
    put('causal-test-results.json',puts)
    report={'geometry_proposals':1,'monomer_nominated':records['nominated'],'full_screened':int(bool(records['ran_seeds'])),
            'full_holdout_seeds':len(set(records['ran_seeds'])&set(c.plan['holdout_seeds'])),
            'pairwise_qualified':len(records['qualified']),'formal_shortlist_passed':int(passes)}
    put('stage-counts.json',report)
    print(json.dumps(report))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prepare',action='store_true')
    if p.parse_args().prepare:preregister()
    else:finish()


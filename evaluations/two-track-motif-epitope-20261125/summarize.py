import csv
import json
import re
import subprocess
from pathlib import Path

root=Path(__file__).resolve().parent
project=root.parents[1]

def load(name):
    return json.loads((root/name).read_text())

def check_manifest(home,name):
    subprocess.run(['sha256sum','--check','--quiet',str(name)],cwd=home,check=True)

queues={}
for row in (root/'queue.tsv').read_text().splitlines():
    at,job,state=row.split('\t')
    queues[job]={'updated_at':at,'state':state}
assert sum(q['state']=='0' for q in queues.values())==6
assert all(q['state'] in ('0','finished') for q in queues.values())
assert all((root/f).is_file() for f in ('QUEUE_EXITED','FINAL_QUEUE_EXITED','SENSITIVITY_QUEUE_EXITED'))
manifests=[
    ('evidence','SHA256SUMS'),
    ('TL1A/A','paired-properties-SHA256SUMS'),
    ('TL1A/A','interface-geometry-SHA256SUMS'),
    ('TL1A/B','pilot-complete-SHA256SUMS'),
    ('IL7RA','CPU-SHA256SUMS'),
    ('IL7RA','EXPERIMENT-SHA256SUMS'),
]
for rel,name in manifests:
    check_manifest(root/rel,name)

drafts=load('draft-changes.json')
for prev in ('submissions/TL1A/20261125_v07','submissions/IL7RA/20261125_v08'):
    check_manifest(project/prev,'SHA256SUMS')
for track,record in drafts.items():
    work=project/record['draft']
    check_manifest(work,'SHA256SUMS')
    with (work/'sequences.csv').open(newline='') as f:
        reader=csv.DictReader(f)
        assert reader.fieldnames==['name','sequence']
        rows=list(reader)
    assert 0<len(rows)==record['count']<=20
    assert len(set(r['sequence'] for r in rows))==len(set(r['name'] for r in rows))==len(rows)
    assert all(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',r['sequence']) for r in rows)
    assert not record['uploaded'] and not record['submitted']

candidates=project/'registry/candidates.tsv'
evaluations=project/'registry/evaluations.tsv'
import hashlib
checks=set()
with candidates.open(newline='') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
candidate_ids={item['candidate_id']:item for item in rows}
assert len(candidate_ids)==len(rows)
assert candidate_ids['tl_fixed2_next_a53n']['status']=='conditional'
assert candidate_ids['tl_fixed2_next_a53n']['rejection_reason']=='local_draft_backup_pending_cross_profile_geometry'
assert all(x['sequence_sha256']==hashlib.sha256(x['sequence'].encode()).hexdigest() for x in rows)
with evaluations.open(newline='') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
new_records=[x for x in rows if x['evaluation_id'].startswith(root.name+':')]
assert len(new_records)==len({x['evaluation_id'] for x in new_records})==14
for item in new_records:
    file=(project/item['summary_path']).resolve()
    assert item['candidate_id'] in candidate_ids and root in file.parents
    assert all((file.parent/name).is_file() for name in
               ('result.json','model.pdb','confidence-native.npz'))

history=load('history/TL1A/decisions.json')
local=load('TL1A/A/decisions.json')
sensitivity=load('sensitivity/status.json')
properties=load('TL1A/A/properties/summary.json')
rfd=load('TL1A/B/stage-counts.json')
il=load('IL7RA/branch-summary.json')
regression=load('evidence/diagnostics/regression-summary.json')
assert sensitivity['stage']=='complete' and sensitivity['paper_candidate']['hard_overlaps']==1
assert rfd['status']=='complete' and rfd['promoted_count']==0
assert il['heldout_seeds_run']==[] and not il['nominated_for_post_screen']
assert len(regression['results'])==9
assert all(abs(x['old_local_best_pair_min']-x['ipsae2_best_pair_min'])<=1e-6 for x in regression['results'])
assert load('ledger-dry-run.json')['new_evaluations']==load('ledger-dry-run.json')['new_candidates']==0

def candidate_observations(data,folder):
    scores={(x['id'],x['seed']):x['scores'] for x in load(folder+'/model-records.json')}
    observation=[]
    for x in data['observations']:
        pick=(x['candidate'],x['seed'])
        entry={k:v for k,v in x.items() if k not in ('pose_to_source','pose_to_screen')}
        entry['candidate_scores']=scores[pick]
        entry['same_seed_parent_scores']=scores[x['parent'],x['seed']]
        entry['pose_to_source']={k:v for k,v in x['pose_to_source'].items() if k!='all_maps'}
        observation.append(entry)
    return observation

report={
    'status':'complete',
    'compute':{'provider':'previously-authorized OpenFold3 environment','gpu':'NVIDIA A100-SXM4-80GB',
               'trisol_used':False,'volcano_used':False,'queue':queues},
    'proxy_protocol':load('preregister.json'),
    'archive':load('evidence/archive-summary.json'),
    'TL1A':{
        'main':'tl_prospective_fixed_2',
        'history':candidate_observations(history,'history/TL1A'),
        'local_variants':candidate_observations(local,'TL1A/A'),
        'A53N':{'candidate_id':properties[0]['id'],
                'disposition':'conditional_property_backup',
                'property_evidence':'TL1A/A/properties/summary.json',
                'local_novelty_report':drafts['TL1A']['qualitative_evidence'][0]['novelty_evidence'],
                'paper_seed':sensitivity['seed'],
                'paper_relative_scores':sensitivity['paper_candidate_vs_parent'],
                'paper_pose':{k:v for k,v in sensitivity['protein_pose'].items() if k!='all_maps'},
                'paper_geometry':sensitivity['geometry_diagnostic']},
        'collision_evidence':'TL1A/A/interface-geometry-and-pae.json',
        'motif_scaffold':{'stages':rfd,'failed_motif_contacts':[0,23],
                          'complex_report':'TL1A/B/complex-motif-reproduction.json'},
        'BindCraft':{'status':'staged','reason':'Both RFD3 prototypes passed the spatial constraint gate.'}
    },
    'IL7RA':{
        'main':'il7_long_design_7_1',
        'property_recheck':'IL7RA/property-review/family-property-recheck.json',
        'existing_property_backup':'il7_independent_surface_f847376e8d',
        'alternate_epitope':{'status':il['state'],'stage_counts':il['geometry_counts'],
                            'representative':il['screen_candidate'],'disposition':il['go_no_go_reason'],
                            'archive_directional_pae':'IL7RA/property-review/archived-low-directional-pae.json',
                            'screen_report':'IL7RA/property-review/alternate-full-review.json'},
    },
    'orthogonal_diagnostic':'orthogonal/diagnostic.json',
    'metric_regression':{'checked_cases':len(regression['results']),
                         'source':'evidence/diagnostics/regression-summary.json',
                         'use_for_promotion':False},
    'central_registry':load('ledger-apply.json'),
    'pre_screen_training_data':load('selector/coverage.json'),
    'drafts':drafts,
    'validation':{'verified_manifests':[f'{d}/{m}' for d,m in manifests],
                  'registries_idempotent':True,'official_evaluation_verified':False},
    'uploaded':False,'submitted':False,
}
(root/'round-summary.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'status':report['status'],'drafts':{k:v['count'] for k,v in drafts.items()},'registered_evidence':len(new_records)}))

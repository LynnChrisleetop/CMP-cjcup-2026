from pathlib import Path
import hashlib,json

work=Path(__file__).resolve().parent
project=work.parents[3]
def read(name):
    return json.loads((work/name).read_text())
def dump(name,data):
    f=work/name
    temp=f.with_suffix('.pending')
    temp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    temp.replace(f)
def sha(path):
    with path.open('rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()
rel=lambda p:str(p.relative_to(project))

state=read('state.json')
assert state['stage']=='complete'
plan=read('plan.json')
runtime=json.loads((work.parents[2]/'two-track-calibration-20261125/bridge/profiles.json').read_text())['runtime_commit']
records=read('model-records.json')
folds=read('complex/monomer/results.json')
nominees={x['id']:x for x in plan['nominees']}
assert len(state['qualified'])<=len(nominees)
active={x['id'] for x in records if x.get('passed') and x['seed']==plan['screen_seed']}
candidates=[]
proposals=[]
paths=[]
for ident,c in nominees.items():
    source=project/c['source']
    assert sha(source)==c['design_reference_sha256']
    stage='passed_holdouts' if ident in state['qualified'] else 'monomer_failed' if not folds[ident]['passed'] else 'holdout_failed' if ident in active else 'complex_failed'
    candidates.append(dict(candidate_id=ident,target_id='TL1A',sequence=c['sequence'],sequence_sha256=c['sequence_sha256'],
        source=rel(source),source_sha256=sha(source),generation_config_path=rel(work/'plan.json'),
        generation_config_sha256=sha(work/'plan.json'),status=stage,method='tail72 Q54 plus one-factor Arg30 terminal-group comparison',
        reason='see raw complete complex geometry and blinded validation'))
    paths.append(source)
for row in records:
    seed=row['seed']
    identifier=row['id']
    summary=Path(row['summary_path'])
    folder=summary.parent
    files=[folder/f for f in ('model.pdb','model.cif','confidence-native.npz','schedule-trace.json','result.json')]+[summary]
    assert sha(folder/'confidence-native.npz')==row['raw_confidence_sha256']
    assert sha(folder/'model.pdb')==row['model_sha256']
    role='matched_control' if identifier in plan['controls'] else 'screen' if seed==plan['screen_seed'] else 'independent_holdout'
    proposals.append(dict(evaluation_id=f'two-track-tail72-stability-20261127:TL1A:dual-site:{identifier}:{seed}',
       candidate_id=identifier,evaluator_name='ESMFold2 and strict ipSAE_min',evaluator_version=runtime,evaluation_role=role,
       seed=seed,status='completed',summary_path=rel(summary),summary_sha256=sha(summary),config_path=rel(work/'plan.json'),
       artifacts={rel(p):sha(p) for p in files}))
    paths.extend(files)
dump('candidate-proposals.json',candidates)
dump('central-evaluation-proposals.json',proposals)
by={(x['id'],x['seed']):x for x in records}
review=[]
for row in records:
    if row['id'] not in nominees:continue
    prop=row['properties']
    parent=by[(plan['controls'][0],row['seed'])]['properties']
    patch={k:prop['atom_patch_A2_by_radius'][k]-parent['atom_patch_A2_by_radius'][k] for k in prop['atom_patch_A2_by_radius']}
    review.append(dict(candidate=row['id'],seed=row['seed'],candidate_ipSAE=row['scores']['best_pair_min'],
                     score_deltas_vs_tail72=row['paired_tail72_delta'],score_deltas_vs_fixed2=row['paired_fixed2_delta'],score_deltas_vs_single_K54Q=row['paired_single_k54q_delta'],
                     geometry=row['geometry'],raw_pose=row['own_design_pose'],paired_parent_pose=row['matched_parent_pose'],
                     hydrophobic_pp_delta=prop['total_hydrophobic_pct']-parent['total_hydrophobic_pct'],
                     max_residue_patch_delta_A2=prop['maximum_residue_patch_A2']-parent['maximum_residue_patch_A2'],
                     max_atomic_patch_delta_A2_by_radius=patch,passed=row['passed']))
dump('branch-summary.json',dict(state=state,fresh_monomers=folds,blinded_records=review,full_predictions=len(proposals),
     frozen_candidate_eligibility=[dict(candidate=x['candidate_id'],status=x['status']) for x in candidates],
     draft_updated=False,uploaded=False,submitted=False))
paths.extend(work/name for name in ('branch-summary.json','state.json','plan.json','run.py','finalize.py','audit.json',
   'prepare.py','dispatch.sh','candidate-proposals.json','central-evaluation-proposals.json',
   'model-records.json','complex/monomer/results.json'))
paths.extend((work/'complex/monomer').glob('*.cif'))
(work/'RESULT-SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(work)}\n' for p in sorted(set(paths))))
print(state)

from pathlib import Path
import hashlib
import json

work=Path(__file__).resolve().parent
batch=work.parents[1]
evaluations=batch.parent
project=evaluations.parent
def read(f,d=None):
    return json.loads(f.read_text()) if f.is_file() else d
def dump(path,data):
    pending=path.with_suffix('.pending')
    pending.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    pending.replace(path)
def sha(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def rel(p):
    return str(p.relative_to(project))

state=read(work/'inference-state.json')
if state is None:
    logs={name:(work/name).read_text().splitlines()[-1] for name in ('queue-state.tsv','inference-queue.tsv') if (work/name).is_file()}
    state=dict(stage='generation_or_geometry_pipeline_failed',terminal_logs=logs)
geometry=read(work/'stage-counts.json',{})
generated=read(work/'selected.json',[])
models=read(work/'inference-records.json',[])
fold=read(work/'complex/monomer/results.json',{})
gplan=work/'plan.json'
iplan=work/'inference-plan.json'
candidates=[]
proposals=[]
allpaths=[]
eligible=set(state.get('qualified',[]))
for q in generated:
    ident=q['id']
    source=project/q['source']
    assert sha(source)==q['design_reference_sha256']
    if ident in eligible:
        level='passed_holdouts'
    elif ident not in fold:
        level='not_nominated'
    elif not fold[ident]['passed']:
        level='monomer_failed'
    else:
        candidate=[row for row in models if row['id']==ident]
        level='not_nominated' if not candidate else (
            'complex_failed' if not candidate[0]['pass_gate'] else 'holdout_failed')
    candidates.append(dict(candidate_id=ident,target_id='TL1A',sequence=q['sequence'],
                           sequence_sha256=q['sequence_sha256'],source=rel(source),source_sha256=sha(source),
                           generation_config_path=rel(gplan),generation_config_sha256=sha(gplan),
                           status=level,method='AF2-Multimer BindCraft native 3stage co-design',reason='see locked geometry and blind records'))
    allpaths.append(source)
nu=read(work/'geometry-audit.json',[])
already={q['candidate_id'] for q in candidates}
for q in nu:
    seq=q['sequence']
    assert len(seq)==80
    if q['id'] in already or set(seq)-set('ACDEFGHIKLMNPQRSTVWY') or 'duplicate_sequence' in q['rejections']:
        continue
    source=project/q['raw_artifact']
    assert sha(source)==q['raw_sha256']
    candidates.append(dict(candidate_id=q['id'],target_id='TL1A',sequence=seq,
                           sequence_sha256=q['sequence_sha256'],source=rel(source),source_sha256=sha(source),
                           generation_config_path=rel(gplan),generation_config_sha256=sha(gplan),
                           status='geometry_failed',method='AF2-Multimer BindCraft native 3stage co-design',
                           reason=','.join(q['rejections'])))
records={}
for row in models:
    control=row['matched_control']
    records[(row['id'],row['seed'])]=(row,'screen' if row['seed']==read(iplan)['screen_seed'] else 'independent_holdout')
    records[(control['id'],control['seed'])]=(control,'matched_control')
for (name,seed),(row,role) in records.items():
    directory=evaluations/row['source']
    definition=directory/'portfolio-analysis.json'
    dump(definition,row)
    files=[definition,directory/'result.json',directory/'model.pdb',directory/'model.cif',
           directory/'confidence-native.npz',directory/'schedule-trace.json']
    assert sha(directory/'model.pdb')==row['model_sha256']
    assert sha(directory/'confidence-native.npz')==row['raw_confidence_sha256']
    proposals.append(dict(evaluation_id=f'{batch.name}:TL1A:bindcraft:{name}:{seed}',
                     candidate_id=name,evaluator_name='ESMFold2 and strict ipSAE_min',
                     evaluator_version=read(iplan)['runtime_commit'],evaluation_role=role,
                     summary_path=rel(definition),summary_sha256=sha(definition),config_path=rel(iplan),seed=seed,
                     status='completed',artifacts={rel(x):sha(x) for x in files}))
    allpaths.extend(files)
dump(work/'candidate-proposals.json',candidates)
dump(work/'central-evaluation-proposals.json',proposals)
dump(work/'branch-summary.json',dict(state=state,stages=geometry,registered_model_proposals=len(proposals),
           candidate_proposals=len(candidates),source_candidates=[dict(id=x['candidate_id'],status=x['status']) for x in candidates],
           required_postchecks=sorted(eligible),submitted=False,uploaded=False))
allpaths.extend(work/k for k in (
    'candidate-proposals.json','central-evaluation-proposals.json','branch-summary.json','stage-counts.json','geometry-audit.json','feature-preflight.json','advanced.json','native-trajectory.json',
    'selected.json','inference-state.json','inference-records.json','input-preflight.json','inference-plan.json','plan.json',
    'complex/monomer/results.json') if (work/k).is_file())
allpaths.extend(work.glob('raw/*'))
allpaths.extend(work.glob('complex/monomer/*.cif'))
(work/'RESULT-SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(work)}\n' for p in sorted(set(allpaths))))
print(f'geometry={geometry} candidates={len(candidates)} model_records={len(proposals)} state={state}')

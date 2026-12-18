from pathlib import Path
import hashlib,json

work=Path(__file__).resolve().parent
project=work.parents[2]
def read(name):
    return json.loads((work/name).read_text())
def dump(name,data):
    dest=work/name
    p=dest.with_suffix('.pending')
    p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    p.replace(dest)
def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()
def rel(path):
    return str(path.relative_to(project))
config=work/'archive-plan.json'
plan=read('archive-plan.json')
state=read('archive-state.json')
assert state['stage']=='complete'
rows=read('archive-model-records.json')
assert len(rows)==state['predictions']
proposals=[]
index=[]
artifacts=[]
for row in rows:
    path=Path(row['summary_path'])
    folder=path.parent
    assert row['config_sha256']==sha(config)
    assets=[path,folder/'result.json',folder/'model.pdb',folder/'model.cif',
            folder/'confidence-native.npz',folder/'schedule-trace.json']
    record={rel(p):sha(p) for p in assets}
    assert record[rel(folder/'model.pdb')]==row['model_sha256']
    assert record[rel(folder/'confidence-native.npz')]==row['raw_confidence_sha256']
    key=row['candidate_id']
    seed=row['seed']
    observation=row.get('observation')
    actual=json.loads((folder/'result.json').read_text())
    assert (actual['id'],actual['seed'],actual['samples'],actual['protocol'])==(key,seed,1,plan['profile'])
    proposals.append(dict(evaluation_id=f'two-track-portfolio-20261126:TL1A:archive:{key}:{seed}',
                          candidate_id=key,evaluator_name='ESMFold2 and strict ipSAE_min',
                          evaluator_version=row['version'],evaluation_role=(
                              'matched_control' if not observation else 'screen' if seed==plan['screen_seed'] else 'independent_holdout'),
                          seed=seed,status='completed',summary_path=rel(path),summary_sha256=record[rel(path)],config_path=rel(config),artifacts=record))
    index.append(dict(id=key,seed=seed,score=row['scores'],summary=rel(path),observation=observation))
    artifacts.extend(assets)
dump('central-evaluation-proposals.json',proposals)
measure=(work/'archive-complex/gpu-events.jsonl')
events=[json.loads(line) for line in measure.read_text().splitlines()] if measure.is_file() else []
dump('archive-branch-summary.json',dict(state=state,proposals=len(proposals),index=index,wall_s=sum(x['wall_seconds'] for x in events),
     postcheck_required=state['qualified'],uploaded=False,submitted=False))
artifacts.extend(work/name for name in ('archive-branch-summary.json','central-evaluation-proposals.json','archive-state.json',
     'archive-plan.json','archive-audit.json','archive-audit.py','run-archive.py','finalize-archive.py','dispatch-archive.sh','seed-usage-audit.json',
     'archive-model-records.json','archive-observations.json') if (work/name).is_file())
(work/'ARCHIVE-SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(work)}\n' for p in sorted(set(artifacts))))
print(json.dumps(state))

from pathlib import Path
import hashlib, json
r=Path(__file__).resolve().parent
project=r.parents[2]
def read(p,d):return json.loads(p.read_text()) if p.is_file() else d
def save(p,data):p.write_text(json.dumps(data,indent=2)+chr(10))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(p):return str(p.relative_to(project))
records=read(r/'model-records.json',[])
conf=r/'blind-config.json'
manifest=[]
for row in records:
    cid,seed=row['id'],row['seed']
    path=r/'inference'/f'seed{seed}'/cid
    files=[path/name for name in ('result.json','model.pdb','model.cif','confidence-native.npz','schedule-trace.json')]
    assert all(f.is_file() for f in files)
    manifest.append(dict(evaluation_id=f'{r.parent.name}:IL7RA:ESMFold2:{cid}:{seed}',candidate_id=cid,
        evaluator_name='ESMFold2',evaluator_version=read(conf,{}).get('runtime_commit'),seed=seed,status='ok',
        evaluation_role='matched_positive_control' if cid=='il7_long_design_7_1' else 'stable_archive_blind_complex',
        summary_path=rel(files[0]),summary_sha256=sha(files[0]),config_path=rel(conf),config_sha256=sha(conf),
        artifacts={rel(p):sha(p) for p in files}))
save(r/'central-evaluation-proposals.json',manifest)
save(r/'candidate-proposals.json',[])
q=read(r/'decisions.json',{}).get('qualified',[])
save(r/'stage-counts.json',dict(archived_monomer_passed=7,old_pilot_geometry_passed=0,
    distinct_stable_archive_nominee=1,new_complex_evaluations=len(records),
    screen_candidate_passes=[x['id'] for x in records if x['seed']==126 and x.get('passed') is True],
    holdout_candidates=q,uploaded=False,submitted=False))

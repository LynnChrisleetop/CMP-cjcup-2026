from pathlib import Path
import hashlib, json
r=Path(__file__).resolve().parent
project=r.parents[3]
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
    manifest.append(dict(evaluation_id=f'{r.parents[1].name}:IL7RA:ESMFold2:{cid}:{seed}',candidate_id=cid,
        evaluator_name='ESMFold2',evaluator_version=read(conf,{}).get('runtime_commit'),seed=seed,status='ok',
        evaluation_role='matched_positive_control' if cid in ('il7_long_design_7_1','il7ra_pf_orient_fixed_design_1_0') else 'partial_stable_backbone_blind_complex',
        summary_path=rel(files[0]),summary_sha256=sha(files[0]),config_path=rel(conf),config_sha256=sha(conf),
        artifacts={rel(p):sha(p) for p in files}))
save(r/'central-evaluation-proposals.json',manifest)
sequences=read(r/'inverse-proposals.json',[])
folds=read(r/'monomer/results.json',{})
panel={x['id'] for x in read(r/'panel.json',[])}
qualified={x['id'] for x in read(r/'decisions.json',{}).get('qualified',[])}
proposals=[]
for row in sequences:
    cid=row['id']
    path=Path(row['source'])
    status='geometry_passed'
    reason='awaiting single-chain or nomination'
    if cid not in panel:
        status='novelty_review'
        reason='missing local novelty clearance'
    if cid in folds:
        status='monomer_passed' if folds[cid]['passed'] else 'monomer_failed'
        reason='common ESMFold2 monomer gate'
    if any(x['id']==cid and not x.get('passed',True) for x in records):
        status='blind_failed'
        reason='preregistered pose, full complex confidence or geometry gate'
    if cid in qualified:
        status='passed_holdouts'
        reason='absolute gate passed; conditional under relative-to-lead 0.05 window; preserve current draft'
    proposals.append(dict(candidate_id=cid,target_id='IL7RA',sequence=row['sequence'],
       sequence_sha256=row['sequence_sha256'],source=rel(path),source_sha256=sha(path),
       parent_candidate_id='il7ra_pf_orient_fixed_design_1_0',family=row['family'],
       method='RFD3 partial diffusion and SolubleMPNN',generation_config_path=rel(r/'generation-inputs.json'),
       generation_config_sha256=sha(r/'generation-inputs.json'),status=status,reason=reason))
save(r/'candidate-proposals.json',proposals)
gates=read(r/'raw-geometry.json',[])
q=read(r/'decisions.json',{}).get('qualified',[])
save(r/'stage-counts.json',dict(raw_backbones=len(gates),geometry=sum(bool(x['geometry_pass']) for x in gates),
    inverse_draws=len(sequences),monomer_pass=sum(bool(x['passed']) for x in folds.values()),
    new_complex_evaluations=len(records),holdout_candidates=q,uploaded=False,submitted=False))

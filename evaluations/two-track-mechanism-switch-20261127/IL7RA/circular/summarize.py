from pathlib import Path
import hashlib,json
r=Path(__file__).resolve().parent
project=r.parents[3]
batch=r.parents[1].name
def read(path,default):
 p=r/path
 return json.loads(p.read_text()) if p.is_file() else default
def save(path,x):(r/path).write_text(json.dumps(x,indent=2)+'\n')
def relative(p):return str(Path(p).relative_to(project))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
geometry=read('raw-geometry.json',[])
proposed=read('annotated-sequences.json',read('inverse-proposals.json',[]))
monomer=read('monomer/results.json',{})
records=read('model-records.json',[])
qualified={x['id'] for x in read('decisions.json',{}).get('qualified',[])}
rows=[]
for q in proposed:
 cid=q['id']
 status='generated'
 reason='not picked as a distinct top representative'
 if q.get('novelty_decision') not in ('no_conflict_with_available_local_refs','pending',None):
  status='novelty_review';reason=q['novelty_decision']
 if cid in monomer:
  status='monomer_passed' if monomer[cid]['passed'] else 'monomer_failed'
  reason='' if monomer[cid]['passed'] else 'single-chain pLDDT or CA RMSD'
 if any(x['id']==cid and not x.get('passed',True) for x in records):
  status='blind_failed';reason='absolute score, recovered pose or interface gate failed'
 if cid in qualified:
  status='passed_holdouts';reason=''
 rows.append(dict(candidate_id=cid,target_id='IL7RA',sequence=q['sequence'],sequence_sha256=q['sequence_sha256'],
                 source=relative(q['source']),source_sha256=sha(q['source']),native_generator_source=relative(q['source_raw']),
                 native_generator_sha256=sha(q['source_raw']),family=q['family'],method='RFD3 circular permutation linker and SolubleMPNN',
                 generation_config_path=relative(r/'design.json'),generation_config_sha256=sha(r/'design.json'),
                 status=status,reason=reason))
save('candidate-proposals.json',rows)
evals=[]
for row in records:
 cid=row['id'];seed=row['seed'];p=r/'inference'/f'seed{seed}'/cid
 result=p/'result.json'
 files=[result,p/'model.pdb',p/'confidence-native.npz',p/'schedule-trace.json']
 conf=r/'blind-config.json'
 role='matched_positive_control' if cid=='il7_long_design_7_1' else 'mechanism_switch_blind_complex'
 evals.append(dict(evaluation_id=f'{batch}:IL7RA:ESMFold2:{cid}:{seed}',candidate_id=cid,evaluator_name='ESMFold2',
      evaluator_version=read('blind-config.json',{}).get('runtime_commit'),evaluation_role=role,seed=seed,status='ok',
      summary_path=relative(result),summary_sha256=sha(result),config_path=relative(conf),config_sha256=sha(conf),
      artifacts={relative(f):sha(f) for f in files}))
save('central-evaluation-proposals.json',evals)
save('stage-counts.json',dict(prototypes=len(geometry),geometry_pass=sum(g['geometry_pass'] for g in geometry),
       structurally_new_geometry_pass=sum(g['geometry_pass'] and not g['archive_fold_matches'] for g in geometry),
       inverse_sequences=len(rows),monomer_evaluations=len(monomer),monomer_pass=sum(q['passed'] for q in monomer.values()),
       full_target_evaluations=len(records),holdout_finalists=sorted(qualified),uploaded=False,submitted=False))

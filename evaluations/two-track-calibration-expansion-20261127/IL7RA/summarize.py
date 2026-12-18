from pathlib import Path
import hashlib,json
r=Path(__file__).resolve().parent
project=r.parents[2]
batch=r.parent.name
def read(path,default):
 p=r/path
 return json.loads(p.read_text()) if p.is_file() else default
def save(path,x):(r/path).write_text(json.dumps(x,indent=2)+'\n')
def relative(p):return str(Path(p).relative_to(project))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
geometry=read('pre-screen.json',[])
proposed=read('annotated-sequences.json',read('inverse-proposals.json',[]))
monomer=read('monomer/results.json',{})
records=read('model-records.json',[])
qualified={x['id'] for x in read('decisions.json',{}).get('qualified',[])}
rows=[]
for q in proposed:
 if q['duplicate_or_parent']:continue
 cid=q['id']
 status='generated'
 reason='not picked as a distinct top representative'
 if not q.get('geometry_pass'):
  status='geometry_failed';reason='distributed interface, conformer or dual-glycan gate'
 if q.get('novelty_decision') not in ('no_conflict_with_available_local_refs','pending','not_run',None):
  status='novelty_review';reason=q['novelty_decision']
 if cid in monomer:
  status='monomer_passed' if monomer[cid]['passed'] else 'monomer_failed'
  reason='' if monomer[cid]['passed'] else 'single-chain pLDDT or CA RMSD'
 if any(x['id']==cid and not x.get('passed',True) for x in records):
  status='blind_failed';reason='absolute score, recovered pose or interface gate failed'
 if cid in qualified:
  status='passed_holdouts';reason=''
 conf=q['conditioning_config']
 rows.append(dict(candidate_id=cid,target_id='IL7RA',sequence=q['sequence'],sequence_sha256=q['sequence_sha256'],
                  source=relative(q['source']),source_sha256=sha(q['source']),parent_candidate_id=q['parent'],
                  family=q['backbone'],inverse_arm=q['arm'],method=q['arm']+' paired inverse folding',
                  generation_config_path=relative(conf),generation_config_sha256=sha(conf),
                  status=status,reason=reason))
save('candidate-proposals.json',rows)
evals=[]
for row in records:
 cid=row['id'];seed=row['seed'];p=r/'inference'/f'seed{seed}'/cid
 result=p/'result.json'
 files=[result,p/'model.pdb',p/'confidence-native.npz',p/'schedule-trace.json']
 conf=r/'blind-config.json'
 role='matched_positive_control' if cid=='il7_long_design_7_1' else 'paired_inverse_folding_blind_complex'
 evals.append(dict(evaluation_id=f'{batch}:IL7RA:ESMFold2:{cid}:{seed}',candidate_id=cid,evaluator_name='ESMFold2',
      evaluator_version=read('blind-config.json',{}).get('runtime_commit'),evaluation_role=role,seed=seed,status='ok',
      summary_path=relative(result),summary_sha256=sha(result),config_path=relative(conf),config_sha256=sha(conf),
      artifacts={relative(f):sha(f) for f in files}))
save('central-evaluation-proposals.json',evals)
def count(arm,backbone):
 src=[q for q in proposed if q['arm']==arm and q['backbone']==backbone]
 names=[q['id'] for q in src]
 return dict(raw_draws=len(src),unique_nonparent=sum(not q['duplicate_or_parent'] for q in src),
        geometry_pass=sum(bool(q.get('geometry_pass')) for q in src),
        novelty_pass=sum(q.get('novelty_decision')=='no_conflict_with_available_local_refs' for q in src),
        monomer_count=sum(x in names for x in monomer),monomer_pass=sum(x in names and value['passed'] for x,value in monomer.items()),
        complex_count=sum(q['id'] in names for q in records),holdout_pass=sorted(qualified&set(names)))
save('stage-counts.json',dict(inverse_attempts=read('inverse-execution.json',[]),
    paired={bb:{arm:count(arm,bb) for arm in ('soluble_mpnn','ligand_mpnn')} for bb in ('lead','cp79')},
    total_full_target_evaluations=len(records),holdout_finalists=sorted(qualified),uploaded=False,submitted=False))

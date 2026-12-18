import hashlib,json
from pathlib import Path
r=Path(__file__).resolve().parent
project=r.parents[3]
batch=r.parents[1].name
def load(p,default):
    p=r/p
    return json.loads(p.read_text()) if p.is_file() else default
def emit(p,x):
    target=r/p
    tmp=target.with_suffix('.pending')
    tmp.write_text(json.dumps(x,indent=2)+'\n')
    tmp.replace(target)
def rel(p):return str(Path(p).relative_to(project))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
geom=load('generation-geometry.json',[])
arch=load('archival-audit.json',[])
fold=load('monomer/results.json',{})
nominees=load('screen-nominees.json',[])
models=load('model-records.json',[])
qual={x['id'] for x in load('decisions.json',{}).get('qualified',[])}
generation_states={arm:load(f'{arm}/generation-state.json',{}) for arm in ('free-orientation','fixed-two-fragments')}
proposals=[]
for q in geom:
    cid=q['id']
    status='generated'
    reason=''
    if not q['geometry_pass']:
        status='geometry_failed'
        a=q['probe_frames']['raw']
        failures=[msg for msg,ok in [('two zones/min 3 anchors',a['both_groups'] and len(a['hits'])>=3),
                  ('raw hard clashes',q['raw_hard_overlaps']==0),('three conformers',q['multi_conformer_support']>=3),
                  ('binding backbone burial/contacts',q['geometry']['binder_backbone_burial_A2']>=80 and q['geometry']['binder_residues']>=4),
                  ('double-glycan',q['dual_glycan_pass'])] if not ok]
        reason='; '.join(failures)
    elif q.get('novelty_decision') in {'conflict_review','reference_identity_review'}:
        status='novelty_review'
        reason=q['novelty_decision']+' in pinned reference audit'
    elif q.get('existing_family_match'):
        status='same_existing_family'
        reason='; '.join(q['existing_family_match'])
    elif cid in fold and not fold[cid]['passed']:
        status='monomer_failed'
        reason='single-chain fold quality or RMSD'
    elif any(row['id']==cid and not row.get('passed',True) for row in models):
        status='blind_failed'
        reason='full-target absolute score, recovered pose or interface failed'
    elif cid in qual:
        status='passed_holdouts'
    elif cid in fold:
        status='monomer_passed'
    elif q['geometry_pass']:
        status='geometry_passed'
        reason='representative selection or GPU status pending'
    config=r/q['cohort']/'design.yaml'
    proposals.append(dict(candidate_id=cid,target_id='IL7RA',sequence=q['sequence'],sequence_sha256=q['sequence_sha256'],
        source=rel(q['native']),source_sha256=sha(q['native']),geometry_reference=rel(q['source']),
        generation_config_path=rel(config),generation_config_sha256=sha(config),method='BoltzGen 1 orientation ablation, '+q['cohort'],
        family=q['family'],status=status,reason=reason))
emit('candidate-proposals.json',proposals)
evals=[]
for row in models:
    cid=row['id'];seed=row['seed']
    folder=r/'inference'/f'seed{seed}'/cid
    summary=folder/'result.json'
    paths=[summary,folder/'model.pdb',folder/'confidence-native.npz',folder/'schedule-trace.json']
    conf=r/'blind-config.json'
    evals.append(dict(evaluation_id=f'{batch}:IL7RA:ESMFold2:{cid}:{seed}',candidate_id=cid,
       evaluator_name='ESMFold2',evaluator_version=load('blind-config.json',{}).get('runtime_commit'),
       evaluation_role='matched_positive_control' if cid=='il7_long_design_7_1' else 'portfolio_blind_complex',
       seed=seed,status='ok',summary_path=rel(summary),config_path=rel(conf),config_sha256=sha(conf),
       summary_sha256=sha(summary),artifacts={rel(f):sha(f) for f in paths}))
emit('central-evaluation-proposals.json',evals)
emit('round-progress.json',dict(archive_geometry_pass=[x['id'] for x in arch if x['geometry_pass']],
   generated=len(geom),generation_states=generation_states,
   arm_counts={a:{'generated':sum(x['cohort']==a for x in geom),'geometry_pass':sum(x['cohort']==a and x['geometry_pass'] for x in geom)}
       for a in generation_states},
   single_chain=len(fold),single_chain_reused=sum(bool(q.get('source_seed')) for q in fold.values()),
   single_chain_pass=sum(q['passed'] for q in fold.values()),
   full_complex_evaluations=len(models),full_complex_nominees=nominees,holdout_pass=sorted(qual)))

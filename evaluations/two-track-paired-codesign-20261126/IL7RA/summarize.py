from pathlib import Path
import csv
import hashlib
import json
import sys
r=Path(__file__).resolve().parent
project=r.parents[2]
batch=r.parent.name
def get(p,default):
    return json.loads(p.read_text()) if p.is_file() else default
def emit(p,x):
    target=r/p
    tmp=target.with_suffix('.pending')
    tmp.write_text(json.dumps(x,indent=2)+'\n')
    tmp.replace(target)
def rel(p):return str(p.relative_to(project))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
geometry=get(r/'generation-geometry.json',[])
raw_complete=[x for d in r.glob('route-*') for x in get(d/'completed.json',[])]
monomer=get(r/'monomer/results.json',{})
records=get(r/'blind-paired-summary.json',[])
public=get(r/'public-smoke/completed.json',[])
finalists=get(r/'independent-finalists.json',[])
items={v['id']:v for v in geometry}
trace=r/'public-smoke/gpu-trace.csv'
peak=None
if trace.is_file():
    with trace.open(newline='') as source:
        vals=[int(a[' memory.used [MiB]'].split()[0]) for a in csv.DictReader(source)
              if a.get(' memory.used [MiB]','').strip()]
        peak=max(vals) if vals else None
monomer_gate=get(r/'monomer-gate.json',{})
nominations={q['id'] for q in finalists}
candidates=[]
proposals=[]
for raw in raw_complete:
    cid=raw['id']
    item=items.get(cid)
    source=Path(raw['source'])
    conf=Path(raw['confidence'])
    reason=[]
    status='generated'
    if item is None:
        reason.append('geometry gate pending')
    elif not item['passed']:
        status='geometry_failed'
        if not item['conformer']['observed']['passed']:
            reason.append('failed observed multi-group anchor coverage or hard-atom cutoff')
        if not item['experimental_conformer_gate']:
            reason.append('failed experimental conformer geometry')
        g=item['geometry']
        if g['binder_residues']<4 or g['target_residues']<4 or g['binder_backbone_burial_A2']<80:
            reason.append('insufficient common-backbone interface contacts or burial')
        if item['nearest_prior_footprint_J']>.2 or item['prior_approach_max_cosine']>.9:
            reason.append('old footprint or approach overlap')
        if not item['dual_glycan_pass']:
            reason.append('failed dual glycan or terminal anchor gate')
        if not reason:reason.append('failed archived conformer gate')
    elif cid not in monomer:
        status='geometry_passed'
    elif not monomer[cid]['passed']:
        status='monomer_failed'
        reason.append('did not reach pLDDT 70 and design CA RMSD at most 4 A')
    elif cid in nominations:
        status='passed_holdouts'
    elif any(row['id']==cid and not row.get('passed',True) for row in records):
        status='blind_failed'
        reason.append('failed full-target blind structural or paired score gate')
    else:
        status='monomer_passed'
    arm='route-2' if cid.startswith('il7ra_bc_grouped1_') else 'route-1'
    config=r/arm/'plan.json'
    candidates.append(dict(candidate_id=cid,target_id='IL7RA',sequence=raw['sequence'],
                       sequence_sha256=hashlib.sha256(raw['sequence'].encode()).hexdigest(),
                       source=rel(source),source_sha256=sha(source),confidence_path=rel(conf),confidence_sha256=sha(conf),
                       method='BindCraft native 3stage + grouped anchor loss' if arm=='route-2' else 'BindCraft native 3stage',
                       generation_config_path=rel(config),generation_config_sha256=sha(config),seed=raw['seed'],
                       native_filter_result=raw['native_filter_result'],status=status,reason='; '.join(reason)))
for row in records:
    seed=row['seed']
    cid=row['id']
    result=r/'inference'/f'seed{seed}'/cid
    summary=result/'result.json'
    actual=get(summary,{})
    assert actual and actual['seed']==seed and actual['id']==cid
    artifacts=[summary,result/'model.pdb',result/'confidence-native.npz',result/'schedule-trace.json']
    reference=project/'evaluations/two-track-calibration-20261125/bridge/profiles.json'
    profiles=get(reference,{})
    proposals.append(dict(evaluation_id=f'{batch}:IL7RA:ESMFold2:{cid}:{seed}',
      candidate_id=cid,evaluator_name='ESMFold2',evaluator_version=profiles.get('runtime_commit',actual.get('protocol')),
      evaluation_role='matched_positive_control' if cid=='il7_long_design_7_1' else 'independent_blind_full_target',seed=seed,status='ok',summary_path=rel(summary),
      config_path=rel(r/'blind-config.json'),summary_sha256=sha(summary),
      artifacts={rel(p):sha(p) for p in artifacts}))
emit('candidate-proposals.json',candidates)
emit('central-evaluation-proposals.json',proposals)
emit('progress-summary.json',dict(public_native_complete=len(public),public_gpu_peak_MiB=peak,public_trajectory_seconds=public[0]['trajectory_seconds'] if public else None,
     private_native_complete=len(raw_complete),geometry_evaluated=len(geometry),geometry_pass=sum(x['passed'] for x in geometry),monomer_records=len(monomer),
     monomer_pass=sum(x['passed'] for x in monomer.values()),blind_nominees=monomer_gate.get('selected',[]),
     blind_predictions=len(records),holdout_finalists=sorted(nominations),
     last_queue_step=(r/'queue-state.tsv').read_text().splitlines()[-1]))

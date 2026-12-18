import argparse
import csv
import fcntl
import hashlib
import json
import os
import re
from pathlib import Path
from collections import defaultdict

root=Path(__file__).resolve().parent
project=root.parents[1]
registry=project/'registry'
routes=[
    ('TL1A','crossover/paper_schedule',None,'Cross-schedule same-seed matched panel'),
    ('TL1A','crossover/history',None,'Cross-schedule same-seed matched panel'),
    ('TL1A','TL1A/rfd3','ledger-proposals.json','RFD3 extended motif restraints plus MPNN'),
    ('TL1A','TL1A/bindcraft','ledger-proposals.json','BindCraft trimer co-design'),
    ('TL1A','TL1A/bindcraft-partial','ledger-proposals.json','BindCraft soft-logits diagnostic snapshot only'),
    ('IL7RA','IL7RA/c25','ledger-proposals.json','Conservative independent parent interface test'),
    ('IL7RA','IL7RA/alternate','ledger-proposals.json','Alternative accessible epitope design'),
    ('IL7RA','IL7RA/alternate-boltz','ledger-proposals.json','Matched BoltzGen glycan exclusion ablation'),
]
parser=argparse.ArgumentParser()
parser.add_argument('--apply',action='store_true')
args=parser.parse_args()

def read(path, default=None):
    return json.loads(path.read_text()) if path.exists() else default

def tsv(path):
    with path.open(newline='') as f:
        rd=csv.DictReader(f,delimiter='\t')
        return rd.fieldnames,list(rd)

def write(path, rows, fields=None):
    if fields is None:
        fields=sorted(set().union(*(x.keys() for x in rows))) if rows else []
    tmp=path.with_suffix('.pending')
    with tmp.open('w',newline='') as stream:
        out=csv.DictWriter(stream,fields,delimiter='\t')
        out.writeheader();out.writerows(rows)
    tmp.replace(path)

def sha_bytes(message):
    return hashlib.sha256(message).hexdigest()

def sha(f):
    return sha_bytes(f.read_bytes())

def file_rel(f):
    return str(f.relative_to(project))

cfile=registry/'candidates.tsv'
efile=registry/'evaluations.tsv'
lockfile=registry/'.candidate-evaluation-write.lock'
control_file=root/'preregister.json'
control_ref=read(control_file)
target_manifest_sha=sha(project/'targets/target_manifest_2026-11-03.json')
with lockfile.open('a') as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    cf,old=tsv(cfile)
    ef,old_evidence=tsv(efile)
    by_id={row['candidate_id']:row for row in old}
    byseq={}
    for row in old:
        key=(row['target_id'],row['sequence_sha256'])
        byseq.setdefault(key,row)
        assert row['sequence_sha256']==sha_bytes(row['sequence'].encode())
    assert len(by_id)==len(old)
    seen_paths={e['summary_path'] for e in old_evidence}
    eids={e['evaluation_id'] for e in old_evidence}
    assert len(eids)==len(old_evidence)
    promotions=read(root/'draft-changes.json',{})
    placement={row['id']:row['role'] for t in promotions.values() for row in t.get('roles_updated',[])}
    disposition={
        'internal_reserve':('conditional','cross_schedule_geometry_risk'),
        'conditional_property_backup':('conditional','local_draft_backup_pending_cross_profile_geometry'),
        'conditional_protocol_backup':('conditional','local_draft_property_backup_with_schedule_rank_reversal'),
        'developability_backup':('shortlisted','verified_local_draft_property'),
        'priority_candidate':('shortlisted','verified_local_draft_priority'),
        'independent_backup':('shortlisted','verified_local_draft_independent'),
    }
    new=[]
    updated=[]
    new_evidence=[]
    provenance=[]
    observations=[]
    coverage=defaultdict(int)
    for track,route,sfile,method in routes:
        p=root/route
        input_file=(p/sfile) if sfile else None
        if input_file and not input_file.is_file():
            input_file=next((p/f for f in ('proposals.json','geometry.json','panel.json') if (p/f).is_file()),None)
        rows=read(input_file,[]) if input_file else []
        d=read(p/'decisions.json',{})
        qualified={x['id'] for x in d.get('qualified',[])}
        folds=read(p/'monomer/results.json',{})
        task=read(p/'evaluation-state.json',{})
        nominated={row['id'] for row in read(p/'nominations.json',[])}
        observations_by_id=defaultdict(list)
        for rec in d.get('observations',[]):
            observations_by_id[rec['candidate']].append(rec)
        for proposal in rows:
            cid=proposal['id']
            seq=proposal.get('sequence') or by_id[cid]['sequence']
            digest=sha_bytes(seq.encode())
            assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',seq)
            if proposal.get('sequence_sha256'):assert digest==proposal['sequence_sha256']
            status,reason='unassessed','not_nominated_under_screen_cap'
            evaluated=observations_by_id[cid]
            if proposal.get('geometry_pass') is False:
                status,reason='geometry_failed',','.join(proposal.get('rejection_reasons',[]))
            if cid in folds and folds[cid].get('passed') is False:
                status,reason='monomer_failed','single_chain_fold_failed_pre_registered_gate'
            if evaluated and not evaluated[-1]['remaining_lanes']:
                if evaluated[-1]['seed']==control_ref['screen_seed']:
                    status='complex_failed'
                else:
                    status='holdout_failed'
                reason='locked_proxy_gate_seed_'+str(evaluated[-1]['seed'])
            if task.get('stage')=='failed' and cid in nominated and not evaluated:
                status,reason='pipeline_failed','see_evaluation_state_log'
            if cid in qualified:
                status,reason='conditional','holdouts_passed_pending_property_or_novelty'
            if cid in placement:
                status,reason=disposition[placement[cid]]
            key=(track,digest)
            canonical=byseq.get(key)
            if cid in by_id:assert by_id[cid]['sequence_sha256']==digest
            if canonical is None:
                parent=proposal.get('parent',proposal.get('parent_id',''))
                item=dict(candidate_id=cid,target_id=track,molecule_type='minibinder',sequence=seq,length_aa=len(seq),
                          sequence_sha256=digest,origin_run_id=root.name+'/'+route,parent_candidate_id=parent,
                          target_manifest_sha256=target_manifest_sha,generation_method=method,
                          generation_config_sha256=sha(input_file),status=status,
                          rejection_reason=reason)
                assert cid not in by_id
                byseq[key]=item;by_id[cid]=item;new.append(item)
                canonical=item
            if cid in placement and (canonical['status'],canonical['rejection_reason'])!=(status,reason):
                canonical['status']=status
                canonical['rejection_reason']=reason
                if canonical not in new:
                    updated.append(canonical['candidate_id'])
            coverage[status]+=1
            provenance.append(dict(route=route,source_candidate_id=cid,canonical_id=canonical['candidate_id'],
                 track=track,sequence_sha256=digest,source=file_rel(input_file),status=status,
                 evidence_seeds=','.join(str(v['seed']) for v in evaluated),reason=reason))
        for raw in read(p/'model-records.json',[]):
            cid=raw['id']
            root_path=root.parent/raw['source']
            result_path=(root_path/'result.json').resolve()
            route_sequence=read(p/'inference/inputs/sequences.json')[cid]
            key=(track,sha_bytes(route_sequence.encode()))
            canonical=byseq[key]['candidate_id']
            source=file_rel(result_path)
            assert sha(root_path/'confidence-native.npz')==raw['raw_confidence_sha256']
            assert sha(root_path/'model.pdb')==raw['model_sha256']
            ed=[x for x in observations_by_id[cid] if x['seed']==raw['seed']]
            eid=f"{root.name}:{route}:{cid}:{raw['seed']}:{raw['profile']}"
            result=read(result_path)
            is_crossover=route.startswith('crossover/')
            if source not in seen_paths and eid not in eids:
                label='protocol_crossover' if is_crossover else ('matched_control' if not ed else ('screen_proxy' if raw['seed']==control_ref['screen_seed'] else 'holdout_proxy'))
                seen_paths.add(source);eids.add(eid)
                new_evidence.append(dict(evaluation_id=eid,candidate_id=canonical,sequence_sha256=key[1],
                     target_id=track,target_manifest_sha256=target_manifest_sha,evaluator_name='ESMFold2',
                     evaluator_version='pinned local profile '+raw['profile'],
                     evaluation_role=label,evaluation_config_sha256=sha(p/'profiles.json'),
                     seed=raw['seed'],status='ok',summary_path=source,
                     notes='model proxy only; ' + (
                         'cross-profile same-seed paired comparison' if is_crossover
                         else ','.join(ed[0]['remaining_lanes']) or 'did not advance' if ed
                         else 'paired control')))
            observations.append(dict(route=route,target=track,source_candidate_id=cid,canonical_id=canonical,
                    seed=raw['seed'],profile=raw['profile'],**raw['scores'],
                    legacy_producer_direction_max_10A=result.get('ipSAE',{}).get('10'),
                    model_sha256=raw['model_sha256'],raw_pae_sha256=raw['raw_confidence_sha256'],
                    source=source,kind='model_proxy'))
    for cid,role in placement.items():
        if cid not in by_id:
            assert any(q['source_candidate_id']==cid for q in provenance),cid
            continue
        row=by_id[cid]
        status,reason=disposition[role]
        if (row['status'],row['rejection_reason'])!=(status,reason):
            row.update(status=status,rejection_reason=reason)
            if row not in new:
                updated.append(cid)
    write(root/'candidate-provenance.tsv',provenance)
    write(root/'model-observations.tsv',observations)
    if args.apply:
        if new or updated:write(cfile,[*old,*new],cf)
        if new_evidence:write(efile,[*old_evidence,*new_evidence],ef)
    report=dict(mode='apply' if args.apply else 'dry-run',new_candidates=len(new),
        new_evaluations=len(new_evidence),updated_candidates=sorted(set(updated)),candidate_statuses=dict(coverage),provenance_rows=len(provenance),
        observation_rows=len(observations),uploaded=False,submitted=False)
    (root/f"ledger-{report['mode']}.json").write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))

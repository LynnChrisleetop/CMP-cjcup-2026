#!/usr/bin/env python3
"""Import verified internal evidence, with explicit --apply required."""
import argparse
import collections
import csv
import fcntl
import hashlib
import json
import os
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

work = Path(__file__).resolve().parent
project = work.parents[1]
registry = project / 'registry'
reports = work / 'registration'
pdb = PDBParser(QUIET=True)
profiles = json.loads((work/'bridge/profiles.json').read_text())
screen, holdouts = profiles['screen_seed'], profiles['holdout_seeds']
seeds = [screen, *holdouts]
arms = [
    ('TL1A', 'TL1A-interface', 'selected.json', 'interface-factor.json', 'SolubleMPNN conditional site53 panel', 'tl_prospective_fixed_2'),
    ('IL7RA', 'IL7RA-surface', 'generated.json', 'summary.json', 'SolubleMPNN fixed interface surface redesign', 'il7_boltz_independent_design_3_0'),
    ('TL1A', 'independent/TL1A', 'geometry.json', 'design.yaml', 'BoltzGen independent scaffold', ''),
    ('IL7RA', 'independent/IL7RA', 'geometry.json', 'design.yaml', 'BoltzGen independent scaffold', ''),
    ('TL1A', 'tl1a-two-subunit/TL1A', 'geometry.json', 'design.yaml', 'BoltzGen two-subunit-conditioned independent scaffold', ''),
]
aggregate_fields = ['best_pair_min', 'weakest_pair_min', 'merged_min']
warnings = []


def rel(path):
    return str(Path(path).absolute().relative_to(project))


def read(path, default=None):
    if not path.is_file():
        return default
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        warnings.append(dict(path=rel(path),issue='json_not_ready_or_invalid',error=str(exc)))
        return default


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def seq_hash(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def mtime(path):
    return datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).isoformat()


def read_tsv(path):
    with path.open(newline='', encoding='utf-8') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        return reader.fieldnames, list(reader)


def tempfile_tsv(path, fields, rows):
    with tempfile.NamedTemporaryFile(mode='w', newline='', encoding='utf-8', dir=path.parent,
            prefix=f'.{path.name}.', suffix='.tmp', delete=False) as f:
        rows_out = csv.DictWriter(f, fields, delimiter='\t', extrasaction='raise')
        rows_out.writeheader()
        rows_out.writerows(rows)
        f.flush()
        os.fsync(f.fileno())
        result = Path(f.name)
    return result


def write_tsv(path, fields, rows):
    prep = tempfile_tsv(path, fields, rows)
    os.replace(prep, path)


def write_json(path, payload):
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
            prefix=f'.{path.name}.', suffix='.tmp', delete=False) as out:
        json.dump(payload, out, indent=2, ensure_ascii=False, allow_nan=False)
        out.write('\n')
        temp = Path(out.name)
    os.replace(temp, path)


def manifest(track):
    source = work/'bridge'/track/'inputs'
    fasta = source/'target.fasta'
    msa = source/'target.a3m'
    sequence = ''.join(fasta.read_text().splitlines()[1:])
    lengths = {'TL1A':180, 'IL7RA':219}
    assert len(sequence) == lengths[track]
    chains = 'ABC' if track == 'TL1A' else 'A'
    p = reports/f'{track}-target-input-manifest.json'
    write_json(p, dict(target_id=track, full_evaluation_target_chains=list(chains),
          residues_per_chain=len(sequence), target_sequence_sha256=seq_hash(sequence),
          target_fasta=rel(fasta), target_fasta_file_sha256=digest(fasta),
          target_msa=rel(msa), target_msa_file_sha256=digest(msa),
          target_msa_rows=sum(line.startswith('>') for line in msa.read_text().splitlines()),
          binder_chain='D', binder_msa='query only', templates=False, official_match='unverified'))
    return p,digest(p),digest(msa),len(sequence)*len(chains)


def score(matrix):
    valid = matrix < 10.0
    n = valid.sum(axis=1)
    d0 = np.maximum(1., 1.24*np.cbrt(np.maximum(26,n)-15.)-1.8)
    return float(((valid/(1.+(matrix/d0[:,None])**2)).sum(1)/np.maximum(n,1)).max())


def scores(raw, track):
    n = 180 if track=='TL1A' else 219
    chains = 'ABC' if track=='TL1A' else 'A'
    offset = n*len(chains)
    v = {}
    for i,chain in enumerate(chains):
        arr = raw[i*n:(i+1)*n,offset:],raw[offset:,i*n:(i+1)*n]
        for (a,b),block in zip(((chain,'D'),('D',chain)),arr):
            v[f'{a}_to_{b}'] = score(block)
            v[f'{a}_to_{b}_n_PAE_lt10'] = int((block<10).sum())
    pairs = [min(v[f'{c}_to_D'],v[f'D_to_{c}']) for c in chains]
    v.update(best_pair_min=max(pairs),weakest_pair_min=min(pairs),
             merged_min=min(score(raw[:offset,offset:]),score(raw[offset:,:offset])))
    return v


def validate_result(path, track, cid, seq, metadata):
    result = read(path)
    if result is None:
        return None
    d=path.parent
    seed=int(d.parent.name.removeprefix('seed'))
    profile=profiles['profiles'][result['protocol']]
    assert (result['id'],result['seed'],result['samples'])==(cid,seed,1)
    assert seed in seeds and result['templates'] is False and result['binder_msa']=='query only'
    assert result['gpu']==profiles['device'] and result['msa_sha256']==metadata[2]
    for k,e in [('loops','loops'),('sampling_steps','schedule_entries'),('executed_sampling_steps','executed_steps')]:
        assert result[k]==profile[e],(k,result[k],profile[e])
    structure=d/'model.pdb'
    matrix=d/'confidence-native.npz'
    trace=d/'schedule-trace.json'
    asym=d/'model_10_10.txt'
    for p in (structure,matrix,trace,asym):
        assert p.stat().st_size > 0,p
    model=pdb.get_structure('validated', structure)[0]
    assert ''.join(seq1(r.resname) for r in model['D'] if 'CA' in r)==seq
    expected=(metadata[3]+len(seq),)*2
    with np.load(matrix) as data:
        a=data['pae_angstrom']
        assert a.shape==expected and np.isfinite(a).all(),(a.shape,expected)
        local=scores(a,track)
    directional=0
    for line in asym.read_text().splitlines():
        p=line.split()
        if len(p)>5 and p[4]=='asym' and 'D' in p[:2]:
            assert abs(local[f'{p[0]}_to_{p[1]}']-float(p[5]))<1e-6,p
            directional+=1
    assert directional==(6 if track=='TL1A' else 2)
    return dict(seed=seed,profile=result['protocol'],raw=rel(path.resolve()),
                observed_raw_path=rel(path),raw_reused=path.absolute()!=path.resolve(),
                structure=rel(structure.resolve()),pae=rel(matrix.resolve()),trace=rel(trace.resolve()),
                tracked_directions=directional,
                directional=json.dumps(local,sort_keys=True),**{k:local[k] for k in aggregate_fields})


def nomination_ids(data):
    if isinstance(data, dict):
        data=data.get('nominations',[])
    return {x if isinstance(x,str) else x['id'] for x in data}


def collect_source(arm, metadata, existing_by_id):
    track, route, source, config, method, parent=arm
    base=work/route
    origin=base/source
    independent=route.startswith(('independent/','tl1a-two-subunit/'))
    state_files=['validation-state.json','generation-state.json'] if independent else ['gpu-state.json','queue-state.json']
    state_path,state=next(((base/f,str(x.get('stage','unknown'))) for f in state_files
                          if (x:=read(base/f)) is not None),(None,'pending'))
    if independent and state_path and state_path.name=='generation-state.json':
        state='generation:'+state
    full=read(origin,[])
    selected=nomination_ids(read(base/'selected.json',[]))
    folds={}
    fold_paths={}
    for f in sorted(base.glob('fold-*/results.json')):
        for cid,data in read(f,{}).items():
            assert cid not in folds,(cid,f,fold_paths[cid])
            folds[cid]=data
            fold_paths[cid]=f
    nomfile=base/'nominations.json' if (base/'nominations.json').is_file() else base/'nominees.json'
    nominated=nomination_ids(read(nomfile,[]))
    decision_file=base/('stage-counts.json' if independent else 'final-decision.json')
    final=read(decision_file,{})
    summary_file=base/'properties/summary.json'
    summary={entry['candidate']:entry for entry in read(summary_file,[])}
    paired_lanes=final.get('both_holdouts_support',final.get('independent_property_or_score_confirmation',{}))
    conditional=set(paired_lanes)|set(final.get('aggregation_sensitive_review',{}))|set(final.get('properties_review_required',[]))
    observation_file=base/'complex-observations.json'
    observed={(q['candidate'],q['seed']):q for q in read(observation_file,[])}
    panel_path=base/'inputs/sequences.json' if independent else base/'inference/inputs/sequences.json'
    panel=read(panel_path,{})
    queued_sequences={x['id']:x['sequence'] for x in full}
    generated_ids=set(queued_sequences)
    assert len(generated_ids)==len(full)
    results=collections.defaultdict(list)
    entries=[]
    for f in sorted(base.glob('seed6[123]/*/result.json') if independent else base.glob('inference/seed6[123]/*/result.json')):
        cid=f.parent.name
        seed=int(f.parent.parent.name.removeprefix('seed'))
        seq=queued_sequences.get(cid,panel.get(cid))
        reused_registry_control=False
        if not seq and f.absolute()!=f.resolve() and cid==profiles['bridge_ids'][track][0]:
            control=existing_by_id.get(cid,{})
            if control.get('target_id')==track:
                seq=control['sequence']
                reused_registry_control=True
        try:
            assert seq and (panel.get(cid)==seq or reused_registry_control),(cid,panel_path)
            record=validate_result(f,track,cid,seq,metadata)
        except (OSError, KeyError, AssertionError, ValueError) as exc:
            warnings.append(dict(path=rel(f),issue='raw_validation_error',error=str(exc)))
            continue
        if record is None:
            continue
        side=base/'reviews'/f'seed{seed}'/cid
        # Independent observations share one matched control/pose decision file.
        decision=observation_file if independent else side/'decision.json'
        if not independent and not decision.is_file():
            decision=side/'review.json'
        per_seed_review=observed.get((cid,seed)) if independent else read(decision)
        lanes=None
        if per_seed_review is not None:
            if independent:
                if 'passed' in per_seed_review:
                    lanes=['pose_and_score'] if per_seed_review['passed'] else []
            else:
                lanes=per_seed_review.get('eligible_lanes',per_seed_review.get('lanes_after_checks'))
        decision_error=False
        if per_seed_review and not independent:
            decision_error=('error' in per_seed_review.get('glycan_status','') or
                 (per_seed_review.get('N133') or {}).get('status')=='check_failed')
        row=dict(route=route,target_id=track,source_candidate_id=cid,sequence_sha256=seq_hash(seq),
            is_control=cid not in generated_ids,split='screen' if seed==screen else 'holdout',
            per_seed_decision=rel(decision) if per_seed_review is not None else '',
            final_decision=rel(decision_file) if final else '',
            property_summary=rel(summary_file) if cid in summary else '',
            decision_status='not_reviewed' if lanes is None else ('eligible' if lanes else 'failed_gate'),
            eligible_lanes=','.join(lanes or []),decision_error=decision_error,
            **record)
        results[cid].append(row)
        entries.append(row)
    for row in full:
        cid=row['id']
        seq=row['sequence']
        signature=seq_hash(seq)
        assert row.get('sequence_sha256',signature)==signature
        assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',seq),(route,cid)
        rs=sorted(results.get(cid,[]),key=lambda r:r['seed'])
        evaluated=[r['seed'] for r in rs]
        fold=folds.get(cid)
        flags=nomfile.is_file()
        failed=next((r for r in rs if r['decision_status']=='failed_gate'),None)
        if cid in conditional:
            status='conditional'
            reason=('paired_evidence_supported_pending_novelty_or_draft_review' if not independent
                else 'paired_evidence_supported_properties_and_novelty_review')
            if cid in summary and not summary[cid].get('all_glycans_compatible',False):
                reason='paired_pose_evidence_supported_but_glycan_gate_failed'
        elif failed and failed['decision_error']:
            status,reason='conditional','property_review_execution_error'
        elif failed:
            status='complex_failed' if failed['seed']==screen else 'holdout_failed'
            reason=f"seed_{failed['seed']}_decision_failed"
        elif rs:
            reviewed=[r for r in rs if r['decision_status']=='eligible']
            viable=None
            eliminated=None
            for r in reviewed:
                flags=set(r['eligible_lanes'].split(','))
                if 'score_aggregation_sensitive' in flags:
                    flags.remove('score_aggregation_sensitive')
                    flags.add('score')
                viable=flags if viable is None else viable&flags
                if not viable:
                    eliminated=r['seed']
                    break
            if eliminated is None:
                status,reason='conditional','full_complex_completed_confirmation_or_review_pending'
            else:
                status,reason='holdout_failed',f'no_single_lane_survived_through_seed_{eliminated}'
        elif row.get('geometry_pass') is False:
            status,reason='geometry_failed','backbone_contact_or_geometry_gate_failed'
        elif row.get('gate','eligible')!='eligible':
            status,reason='unassessed','generation_gate_'+str(row['gate'])
        elif fold and not fold['passed']:
            status,reason='monomer_failed','single_chain_fold_gate_failed'
        elif fold is not None and flags and cid not in nominated:
            status,reason='unassessed','not_nominated_under_complex_or_lineage_cap'
        elif cid not in selected:
            status='unassessed'
            reason='duplicate_sequence_not_rescored' if row.get('duplicate') else 'not_selected_for_single_fold'
        else:
            status,reason='generated','awaiting_monomer_or_full_complex_evaluation'
        if status=='conditional':
            drafts=sorted((project/'submissions'/track).glob('20*_v*'))
            if drafts:
                latest=drafts[-1]
                preflight=read(latest/'FINAL_PREFLIGHT.json',{})
                if preflight.get('local_format_pass') and not preflight.get('submitted'):
                    with (latest/'sequences.csv').open(newline='') as stream:
                        retained={(r['name'],seq_hash(r['sequence'])) for r in csv.DictReader(stream)}
                    if (cid,signature) in retained:
                        status,reason='shortlisted','included_in_verified_local_draft_as_backup'
        src=row.get('source')
        if not src and cid in panel:
            selected_row=next((z for z in read(base/'selected.json',[]) if z['id']==cid),{})
            src=selected_row.get('source')
        structure=rel(src) if src and Path(src).is_file() else ''
        configpath=base/config
        if route=='IL7RA-surface' and (base/'protection.json').is_file():
            configpath=base/'protection.json'
        selector_family=row.get('inferred_historical_family') or (
            str(row.get('backbone','')) if independent else parent)
        info=dict(candidate_id=cid,target_id=track,molecule_type='minibinder',sequence=seq,length_aa=len(seq),
            sequence_sha256=signature,first_generated_at=mtime(origin),origin_run_id=f'{work.name}/{route}',
            parent_candidate_id=parent,target_manifest_sha256=metadata[1],
            generation_method=method,generation_config_sha256=digest(configpath),status=status,rejection_reason=reason)
        prov=dict(route=route,target_id=track,source_candidate_id=cid,sequence_sha256=signature,
            actual_state=state,state_path=rel(state_path) if state_path else '',
            candidate_status=status,reason=reason,source_candidate_file=rel(origin),
            source_coordinates=structure,configuration=rel(configpath),input_manifest=rel(metadata[0]),
            scaffold_family_proxy=selector_family,geometry_pass=row.get('geometry_pass',''),
            duplicate_in_source=row.get('duplicate',False),selected_before_monomer=cid in selected,
            fold_records=rel(fold_paths[cid]) if cid in fold_paths else '',monomer_pass=fold.get('passed') if fold else '',
            nominated=cid in nominated,completed_seeds=','.join(map(str,evaluated)),
            final_decision=rel(decision_file) if final else '',
            property_summary=rel(summary_file) if cid in summary else '')
        yield info,prov
    source_report.append(dict(route=route,target_id=track,state=state,state_path=rel(state_path) if state_path else '',
             source_records=len(full),
             completed_new_seed_evidence=sum(not e['is_control'] for e in entries),
             completed_control_seed_evidence=sum(e['is_control'] for e in entries)))
    collected.extend(entries)


def stable_write_plan(mode):
    candidate_path=registry/'candidates.tsv'
    evaluation_path=registry/'evaluations.tsv'
    candidate_fields, old_candidates=read_tsv(candidate_path)
    evaluation_fields, old_evaluations=read_tsv(evaluation_path)
    before={p.name:digest(p) for p in (candidate_path,evaluation_path)}
    known_ids={r['candidate_id']:r for r in old_candidates}
    assert len(known_ids)==len(old_candidates),'duplicate central candidate IDs'
    by_hash={}
    for row in old_candidates:
        signature=seq_hash(row['sequence'])
        assert row['sequence_sha256']==signature,row['candidate_id']
        by_hash.setdefault(signature,[]).append(row)
    old_ids=set(known_ids)
    old_snapshot={cid:r.copy() for cid,r in known_ids.items()}
    new_rows=[]
    changed={}
    provenance=[]
    aliases={}
    metadata={t:manifest(t) for t in ('TL1A','IL7RA')}
    source_rows=list(r for arm in arms for r in collect_source(arm,metadata[arm[0]],known_ids))
    # First prefer the eligible source with most verified matched seeds when a newly generated
    # sequence appears repeatedly. Preserve all source observations in the provenance ledger.
    source_rows.sort(key=lambda pair:(-len(pair[1]['completed_seeds'].split(',')) if pair[1]['completed_seeds'] else 0,
                         not pair[1]['nominated'],pair[0]['status']!='conditional',pair[0]['candidate_id']))
    conflicting=[]
    for incoming, p in source_rows:
        cid,dig,track=incoming['candidate_id'],incoming['sequence_sha256'],incoming['target_id']
        known=known_ids.get(cid)
        same=[r for r in by_hash.get(dig,[]) if r['target_id']==track]
        cross=[r for r in by_hash.get(dig,[]) if r['target_id']!=track]
        if (known and (known['target_id'],known['sequence_sha256'])!=(track,dig)) or (cross and not same):
            conflicting.append(dict(candidate=cid,sequence_sha256=dig,target_id=track,reason='id_or_cross_track_sequence_collision'))
            provenance.append(dict(**p,canonical_candidate_id='',dedup_status='conflict_not_imported'))
            continue
        canonical=known or (same[0] if same else None)
        if canonical is None:
            canonical=incoming
            known_ids[cid]=incoming
            by_hash.setdefault(dig,[]).append(incoming)
            new_rows.append(incoming)
            action='new_case'
        else:
            action='exact_alias' if canonical['candidate_id']!=cid else ('historical_case' if cid in old_ids else 'new_case')
            if (known and cid not in {r['candidate_id'] for r in new_rows}
                       and known['origin_run_id']==incoming['origin_run_id']
                       and (known['status'],known['rejection_reason'])!=(incoming['status'],incoming['rejection_reason'])):
                changed[cid]=dict(known,status=incoming['status'],rejection_reason=incoming['rejection_reason'])
                action='update_current_batch_status'
        canonical_id=canonical['candidate_id']
        aliases[track,cid]=canonical_id
        provenance.append(dict(**p,canonical_candidate_id=canonical_id,dedup_status=action))
    evidence=[]
    labels=[]
    new_evaluations=[]
    evaluation_ids={r['evaluation_id']:r for r in old_evaluations}
    assert len(evaluation_ids)==len(old_evaluations),'duplicate central evaluation IDs'
    by_path={r['summary_path']:r for r in old_evaluations}
    for rec in collected:
        track,cid=rec['target_id'],rec['source_candidate_id']
        canonical_id=aliases.get((track,cid),cid if rec['is_control'] else '')
        canonical=known_ids.get(canonical_id)
        if canonical is None or (canonical['target_id'],canonical['sequence_sha256'])!=(track,rec['sequence_sha256']):
            warnings.append(dict(path=rec['raw'],issue='unresolved_canonical_candidate',candidate_id=cid))
            continue
        route=rec['route']
        pred=work/route/('predict.py' if route.startswith(('independent/','tl1a-two-subunit/')) else 'inference/predict.py')
        role='matched_control' if rec['is_control'] else ('holdout_proxy' if rec['split']=='holdout' else 'screen_proxy')
        eid=f"{work.name}:{route}:{cid}:{rec['seed']}:{rec['profile']}"
        previous=evaluation_ids.get(eid) or by_path.get(rec['raw'])
        if previous:
            assert previous['candidate_id']==canonical_id and previous['summary_path']==rec['raw'],previous
            eid=previous['evaluation_id']
        else:
            notes={k:rec[k] for k in ['profile','per_seed_decision','final_decision','decision_status','split','eligible_lanes','is_control']}
            notes.update(role=role,provenance=rel(reports/'candidate-provenance.tsv'))
            entry=dict(evaluation_id=eid,candidate_id=canonical_id,sequence_sha256=rec['sequence_sha256'],
                 target_id=track,target_manifest_sha256=metadata[track][1],evaluator_name='ESMFold2',
                 evaluator_version=profiles['runtime_commit'],evaluation_role='robustness' if role!='screen_proxy' else 'proxy_evaluation',
                 evaluation_config_sha256=digest(pred),seed=rec['seed'],status='ok',started_at='',finished_at=mtime(project/rec['raw']),
                 summary_path=rec['raw'],notes=json.dumps(notes,separators=(',',':')))
            new_evaluations.append(entry)
            evaluation_ids[eid]=entry
            by_path[rec['raw']]=entry
        evidence.append(dict(**rec,canonical_candidate_id=canonical_id,evaluation_id=eid,role=role))
        if not rec['is_control']:
            labels.append(dict(target_id=track,candidate_id=canonical_id,sequence_sha256=rec['sequence_sha256'],
                 source_candidate_id=cid,origin_run=route,seed=rec['seed'],split=rec['split'],
                 kind='computational_model_proxy_not_experiment',profile=rec['profile'],
                 **{k:rec[k] for k in aggregate_fields},source=rec['raw'],decision=rec['per_seed_decision'],evaluation_id=eid))

    candidates=[changed.get(r['candidate_id'],r) for r in old_candidates]+new_rows
    full_evaluations=old_evaluations+new_evaluations
    assert not set(old_ids)-{r['candidate_id'] for r in candidates}
    assert all(e['candidate_id'] in known_ids for e in new_evaluations)
    assert all(known_ids[cid]==old_snapshot[cid] for cid in old_ids)
    if mode=='apply':
        assert not conflicting,'Resolve ID or cross-target sequence collisions first'
        next_files=[]
        if new_rows or changed:
            next_files.append((tempfile_tsv(candidate_path,candidate_fields,candidates),candidate_path))
        if new_evaluations:
            next_files.append((tempfile_tsv(evaluation_path,evaluation_fields,full_evaluations),evaluation_path))
        # Candidate table is published first, so interruption cannot leave dangling evaluations.
        for temp,dest in next_files:
            os.chmod(temp,dest.stat().st_mode&0o777)
            os.replace(temp,dest)
        dfd=os.open(registry,os.O_RDONLY)
        try:
            os.fsync(dfd)
        finally:
            os.close(dfd)
    else:
        assert before=={p.name:digest(p) for p in (candidate_path,evaluation_path)}
    source_status_fields=['route','target_id','source_candidate_id','candidate_status','canonical_candidate_id','sequence_sha256']
    evidence_fields=['route','target_id','source_candidate_id','canonical_candidate_id','seed','is_control','split','role','raw','per_seed_decision']
    def fields(base, rows):
        return base+sorted({k for r in rows for k in r}-set(base))
    write_tsv(reports/'candidate-provenance.tsv',fields(source_status_fields,provenance),provenance)
    write_tsv(reports/'seed-evidence.tsv',fields(evidence_fields,evidence),evidence)
    write_tsv(reports/'proxy-labels.tsv',fields(['target_id','candidate_id','seed','kind'],labels),labels)
    status=dict(mode=mode,central_tables_modified=mode=='apply' and bool(new_rows or changed or new_evaluations),
          central_sha256_before=before,central_sha256_after={p.name:digest(p) for p in (candidate_path,evaluation_path)},
          source_routes=source_report,candidate_provenance_rows=len(provenance),
          candidate_stage_counts=dict(collections.Counter(x['candidate_status'] for x in provenance)),
          new_central_candidates=len(new_rows),updated_current_batch_candidates=len(changed),
          central_evidence_to_add=len(new_evaluations),seed_evidence_rows=len(evidence),
          model_proxy_labels_excluding_controls=len(labels),
          manifest_kind='actual local evaluation FASTA and target-only MSA',
          historical_duplicate_hash_groups=sum(len(r)>1 for r in by_hash.values()),
          conflicts=conflicting,warnings=warnings,drafts_changed=False,upload_or_submit=False)
    write_json(reports/f'{mode}-summary.json',status)
    print(json.dumps(status,ensure_ascii=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--dry-run',action='store_true',help='Validate and write internal sidecars only (default).')
    group.add_argument('--apply',action='store_true',help='Write central candidate and evaluation TSVs under the existing lock.')
    args=parser.parse_args()
    collected=[]
    source_report=[]
    with (registry/'.candidate-evaluation-write.lock').open('r+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        stable_write_plan('apply' if args.apply else 'dry-run')

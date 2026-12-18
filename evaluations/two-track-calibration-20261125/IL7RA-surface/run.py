import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from prepare import LEAD, PARENT, PILOT, WORK, digest, dump, parser
from review import compare, stable_core


INFERENCE = WORK/'inference'
BRIDGE = WORK.parent/'bridge'
CONFIG = json.loads((WORK/'worker-config.json').read_text())
PROFILES = json.loads((WORK/'profiles.json').read_text())
PROFILE_NAME = CONFIG['profile']
PROFILE = PROFILES['profiles'][PROFILE_NAME]
WEIGHTS = Path(PROFILES['checkpoint_path'])
CANDIDATES = json.loads((WORK/'selected.json').read_text())
PANEL = json.loads((WORK/'panel.json').read_text())
CANDIDATE_IDS = [r['id'] for r in CANDIDATES]
SCREEN_SEED = CONFIG['initial_seed']
HOLDOUTS = CONFIG['holdout_seeds']
CONTROLS = [PARENT,LEAD]


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def state(step, **details):
    dump(WORK/'gpu-state.json',dict(stage=step, timestamp_utc=timestamp(), **details))


def preflight():
    assert PROFILE_NAME == 'paper_schedule' and PROFILE['executed_steps']==68
    assert SCREEN_SEED == PROFILES['screen_seed'] and HOLDOUTS == PROFILES['holdout_seeds']
    assert len(set([SCREEN_SEED,*HOLDOUTS])) == 3
    assert len(CANDIDATE_IDS) == len(set(CANDIDATE_IDS)) > 0
    assert set(PANEL) == set(CONTROLS+CANDIDATE_IDS)
    assert PANEL==json.loads((INFERENCE/'inputs'/'sequences.json').read_text())
    for name in ['inputs/target.a3m','inputs/target.fasta','inputs/ipsae-pinned.py','predict.py']:
        assert digest(INFERENCE/name)==digest(BRIDGE/'IL7RA'/name), name
    assert digest(INFERENCE/'inputs'/'target.a3m')==digest(PILOT/'inputs'/'target.a3m')
    assert digest(WEIGHTS/'config.json')==PROFILES['checkpoint_config_sha256']
    assert digest(WEIGHTS/'model.safetensors.index.json')==PROFILES['checkpoint_index_sha256']
    for name, size in PROFILES['checkpoint_shards'].items():
        assert (WEIGHTS/name).stat().st_size==size, name
    source=WEIGHTS.parent/'biohub-esm'
    rev=subprocess.check_output(['git','-C',source,'rev-parse','HEAD'],text=True).strip()
    assert rev==PROFILES['runtime_commit']
    for name, sha in PROFILES['runtime_source_sha256'].items():
        assert digest(source/name)==sha, name
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=WORK,check=True)
    subprocess.run(['sha256sum','-c','--quiet','review-SHA256SUMS'],cwd=WORK,check=True)
    for filename in [WORK/'fold-paper.py',WORK/'review.py',INFERENCE/'predict.py']:
        compile(filename.read_text(),str(filename),'exec')
    return dict(profile=PROFILE_NAME, screen_seed=SCREEN_SEED, holdout_seeds=HOLDOUTS,
                candidate_ids=CANDIDATE_IDS, controls=CONTROLS, source_runtime_commit=rev,
                checkpoint_config_sha256=PROFILES['checkpoint_config_sha256'],
                target_msa_sha256=digest(INFERENCE/'inputs'/'target.a3m'),
                bridge_config_sha256=digest(WORK/'profiles.json'),
                worker_config_sha256=digest(WORK/'worker-config.json'), gpu_jobs_started=False)


def run(args, log, gpu_inference=False, **extra_env):
    start = time.monotonic()
    env = dict(os.environ, **extra_env)
    status = 'complete'
    try:
        with log.open('a') as stream:
            subprocess.run([sys.executable,'-u',*map(str,args)],env=env,cwd=WORK,
                           stdout=stream,stderr=subprocess.STDOUT,check=True)
    except subprocess.CalledProcessError:
        status = 'error'
        raise
    finally:
        timing=dict(name=log.name, started_as_gpu_inference=gpu_inference, status=status,
                    seconds=round(time.monotonic()-start,3), time_utc=timestamp())
        with (WORK/'timings.jsonl').open('a') as stream:
            stream.write(json.dumps(timing)+'\n')


def nominate(folds):
    generated = {r['id']:r for r in json.loads((WORK/'generated.json').read_text())}
    assert set(folds)==set(CANDIDATE_IDS)
    passed = [generated[cid] for cid in CANDIDATE_IDS if folds[cid]['passed']]
    hydrophobic = lambda r: max(x['hydrophobic_SASA_delta_pp_proxy'] for x in r['template_surface_proxy'].values())
    patch = lambda r: max(x['largest_patch_delta_A2_proxy'] for x in r['template_surface_proxy'].values())
    picks = []
    if passed:
        first=min(passed,key=lambda r:(r['mutation_count'],hydrophobic(r),patch(r),r['id']))
        picks.append(dict(id=first['id'],reason='fewest_edits_among_fold_pass'))
        if len(passed)>1:
            next_best=min((r for r in passed if r['id']!=first['id']),
                          key=lambda r:(patch(r),hydrophobic(r),r['mutation_count'],r['id']))
            picks.append(dict(id=next_best['id'],reason='strongest_worst_template_surface_proxy_among_remaining'))
    assert len(picks)<=CONFIG['max_nominations']
    report = dict(nominations=picks, monomer_pass_count=len(passed),
                  monomer_failed=[cid for cid in CANDIDATE_IDS if not folds[cid]['passed']])
    dump(WORK/'nominations.json',report)
    return [r['id'] for r in picks]


def check_record(seed, cid, require=False):
    directory=INFERENCE/f'seed{seed}'/cid
    result=directory/'result.json'
    if not require and not result.exists():
        return False
    info=json.loads(result.read_text())
    assert info['id']==cid and info['seed']==seed and info['protocol']==PROFILE_NAME, result
    assert info['loops']==PROFILE['loops'] and info['sampling_steps']==PROFILE['schedule_entries']
    assert info['executed_sampling_steps']==PROFILE['executed_steps']
    assert info['gpu']==PROFILES['device'] and info['samples']==1 and not info['templates']
    assert info['binder_msa']=='query only' and info['msa_sha256']==digest(INFERENCE/'inputs'/'target.a3m')
    for required in ('model.pdb','model.cif','confidence-native.npz','schedule-trace.json','model_10_10.txt'):
        assert (directory/required).stat().st_size > 0, directory/required
    return True


def refold(seed, ids):
    queued=[cid for cid in ids if not check_record(seed,cid)]
    if queued:
        run([INFERENCE/'predict.py',WEIGHTS,*queued],WORK/f'complex-seed{seed}.log',gpu_inference=True,
            ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json',ESM_BRIDGE_PROFILE=PROFILE_NAME)
    for cid in ids:
        check_record(seed,cid,require=True)


def pose_pass(pose):
    return (pose['target_core_RMSD_A']<=CONFIG['maximum_target_core_rmsd_A']
            and pose['binder_RMSD_A']<=CONFIG['maximum_binder_rmsd_A']
            and pose['contact_Jaccard']>=CONFIG['minimum_contact_jaccard'])


def evaluate(seed, cid):
    directory=WORK/'reviews'/f'seed{seed}'/cid
    directory.mkdir(parents=True,exist_ok=True)
    path=directory/'review.json'
    seed_dir=INFERENCE/f'seed{seed}'
    args=[WORK/'review.py','--candidate',cid,'--seed-dir',seed_dir,'--output',path]
    if seed in HOLDOUTS:
        args.extend(['--holdout',seed])
    run(args,directory/'review.log')
    result=json.loads(path.read_text())['seeds'][str(seed)]
    retained_pose=pose_pass(result['pose_vs_template'])
    cross_seed=[]
    if seed in HOLDOUTS:
        mask,_=stable_core()
        after=parser.get_structure('holdout',seed_dir/cid/'model.pdb')[0]
        references=[SCREEN_SEED,*HOLDOUTS[:HOLDOUTS.index(seed)]]
        for other_seed in references:
            before=parser.get_structure('earlier',INFERENCE/f'seed{other_seed}'/cid/'model.pdb')[0]
            cross_seed.append(dict(reference_seed=other_seed,**compare(before,after,mask)))
        retained_pose=retained_pose and all(pose_pass(x) for x in cross_seed)
    geometry_pass=retained_pose and result['hard_clashes']==0
    confidence_supported=result['ipsae_min']>0
    property_support=(result['paired_delta_vs_parent']>=-CONFIG['maximum_score_drop_vs_parent']
                      and result['observed_hydrophobic_SASA_delta_pp'] < 0
                      and result['observed_largest_patch_delta_A2'] <= 0)
    score_support=result['paired_delta_vs_lead']>=CONFIG['minimum_gain_vs_lead']
    lanes=[name for name, support in [('property',property_support),('score',score_support)]
           if support and geometry_pass and confidence_supported]
    glycan='not_run_failed_screen_or_property_and_score'
    glycan_fields=None
    if lanes:
        glycan_path=directory/'review-with-N182.json'
        glycan_args=list(args)
        glycan_args[glycan_args.index(path)]=glycan_path
        try:
            run([*glycan_args,'--glycan'],directory/'glycan-review.log')
            glycan_fields=json.loads(glycan_path.read_text())['seeds'][str(seed)]['N182_geometry_only']
            glycan='compatible_geometric_conformers' if glycan_fields['target_and_binder_compatible'] else 'no_compatible_geometric_conformer'
        except subprocess.CalledProcessError:
            glycan='check_error_see_glycan_review_log'
        if glycan!='compatible_geometric_conformers':
            lanes=[]
    result.update(candidate_id=cid, cross_seed_pose=cross_seed, geometry_pass=geometry_pass,
                  confidence_supported=confidence_supported,
                  property_support=property_support, score_support=score_support,
                  glycan_status=glycan, glycan_geometry=glycan_fields, eligible_lanes=lanes)
    dump(directory/'decision.json',result)
    return result


def checksums(records, folds):
    files=[WORK/name for name in ('run.sh','run.py','worker-config.json','profiles.json','fold-paper.py',
                                  'nominations.json','final-decision.json','gpu-preflight.json','gpu-state.json')]
    files += [INFERENCE/'predict.py',INFERENCE/'inputs'/'sequences.json',WORK/'fold-paper'/'results.json']
    files.extend(Path(item['prediction_path']) for item in folds.values())
    for row in records:
        seed,cid=row['seed'],row['candidate_id']
        dest=WORK/'reviews'/f'seed{seed}'/cid
        files.extend([dest/'review.json',dest/'decision.json'])
        if row['glycan_geometry']:
            files.extend([dest/'review-with-N182.json',dest/f'N182-seed{seed}'/'glycan'/'summary.json'])
            structure=row['glycan_geometry'].get('path')
            if structure:
                files.append(Path(structure))
        for name in [cid,*CONTROLS]:
            output=INFERENCE/f'seed{seed}'/name
            files.extend(output/x for x in ('result.json','schedule-trace.json','model.pdb',
                                            'model.cif','confidence-native.npz','model_10_10.txt'))
    (WORK/'gpu-SHA256SUMS').write_text(''.join(f'{digest(p)}  {p.relative_to(WORK)}\n' for p in sorted(set(files))))
    subprocess.run(['sha256sum','-c','--quiet','gpu-SHA256SUMS'],cwd=WORK,check=True)


def execute():
    state('monomer_fold', profile=PROFILE_NAME, seed=SCREEN_SEED, candidates=CANDIDATE_IDS)
    run([WORK/'fold-paper.py',WEIGHTS],WORK/'monomer-fold.log',gpu_inference=True)
    folds=json.loads((WORK/'fold-paper'/'results.json').read_text())
    nominations=nominate(folds)
    active={cid:{'score','property'} for cid in nominations}
    decisions=[]
    ran_seeds=[]
    for seed in [SCREEN_SEED,*HOLDOUTS]:
        ids=sorted(cid for cid,lanes in active.items() if lanes)
        if not ids:
            break
        state('complex_screen' if seed==SCREEN_SEED else 'complex_holdout',seed=seed,
              candidates=ids, controls=CONTROLS, planned_holdout_seeds=HOLDOUTS)
        refold(seed,CONTROLS+ids)
        ran_seeds.append(seed)
        for cid in ids:
            row=evaluate(seed,cid)
            active[cid].intersection_update(row['eligible_lanes'])
            decisions.append(row)
    reasons={}
    grants={}
    for cid in nominations:
        rows=[r for r in decisions if r['candidate_id']==cid]
        queued_holds=[r['seed'] for r in rows if r['seed'] in HOLDOUTS]
        reasons[cid]=dict(evaluated_seeds=[r['seed'] for r in rows],
                          evaluated_holdouts=queued_holds, surviving_lanes=sorted(active[cid]))
        if set(queued_holds)==set(HOLDOUTS) and active[cid]:
            grants[cid]=sorted(active[cid])
    label='paired_confirmation_supported' if grants else 'no_paired_promotion'
    issues=Counter(r['glycan_status'] for r in decisions if 'error' in r['glycan_status'])
    dump(WORK/'final-decision.json',
         dict(stage='complete', result=label, profile=PROFILE_NAME, model_official_equivalence='unverified',
              generated_after_dedup=json.loads((WORK/'summary.json').read_text())['unique_sequences'],
              monomer_count=len(folds), monomer_pass=sum(x['passed'] for x in folds.values()),
              complex_nominations=nominations, planned_holdout_seeds=HOLDOUTS, run_seeds=ran_seeds,
              independent_property_or_score_confirmation=grants, per_candidate=reasons,
              glycan_errors=dict(issues), full_records=decisions, draft_or_registry_changed=False,
              upload_or_submit=False))
    state('complete',result=label, confirmation_candidates=grants)
    checksums(decisions,folds)
    print(json.dumps(dict(status=label, confirmation_candidates=grants, run_seeds=ran_seeds)),flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description='Queue-safe local IL7 surface fold and confirmation worker.')
    cli.add_argument('--validate-only',action='store_true')
    flags=cli.parse_args()
    verified=preflight()
    dump(WORK/'gpu-preflight.json',verified)
    if flags.validate_only:
        print(json.dumps(verified),flush=True)
    else:
        try:
            execute()
        except Exception as exc:
            state('failed', error=type(exc).__name__, detail=str(exc))
            raise

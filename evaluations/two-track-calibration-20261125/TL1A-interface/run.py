import argparse
import hashlib
import json
import os
import runpy
import subprocess
import sys
import time
from datetime import datetime,timezone
from pathlib import Path

import numpy as np

work=Path(__file__).resolve().parent
bridge=work.parent/'bridge'
inference=work/'inference'
io=runpy.run_path(str(bridge/'review.py'))
properties=runpy.run_path(str(work.parent/'diagnostics'/'archive-diagnostics.py'))
review=io['context']
config=json.loads((work/'protocol.json').read_text())
profiles=json.loads((work/'profiles.json').read_text())
weights=Path(profiles['checkpoint_path'])
parent=config['parent']
selected=json.loads((work/'selected.json').read_text())
ids=[x['id'] for x in selected]
panel_rows=json.loads((work/'panel.json').read_text())
panel={x['id']:x for x in panel_rows}
screen=config['initial_seed']
holdouts=config['holdout_seeds']
glycan_template=work.parents[1]/'tl1a-rfd4-comparison-20261125'/'fixed_2'
scope=('best_pair_min','worst_pair_min','merged_min')
target='TL1A'
target_msa=inference/'inputs/target.a3m'


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    tmp.replace(path)


def state(step, **extra):
    dump(work/'gpu-state.json',dict(stage=step,updated_utc=timestamp(),**extra))


def preflight():
    assert [screen,*holdouts]==[profiles['screen_seed'],*profiles['holdout_seeds']]==[61,62,63]
    assert len(ids)==len(set(ids))==4
    assert set(config['preferred_pair']+config['fallback_pair'])==set(ids)
    assert [x['id'] for x in panel_rows]==[parent,*ids]
    for cid,r in panel.items():
        assert len(r['sequence'])==80 and r['binder_chain']=='D'
        assert hashlib.sha256(r['sequence'].encode()).hexdigest()==r['sequence_sha256']
        source=review['parser'].get_structure('source',r['source'])[0]
        assert ''.join(properties['Bio'].SeqUtils.seq1(x.resname) for x in source['D'])==panel[parent]['sequence']
        edits=[i for i,(a,b) in enumerate(zip(r['sequence'],panel[parent]['sequence']),1) if a!=b]
        assert edits==([] if cid==parent else [53])
    assert json.loads((inference/'inputs/sequences.json').read_text())=={cid:r['sequence'] for cid,r in panel.items()}
    for file in ('inputs/target.a3m','inputs/target.fasta','inputs/ipsae-pinned.py','predict.py'):
        assert sha(inference/file)==sha(bridge/target/file),file
    assert sha(work/'profiles.json')==sha(bridge/'profiles.json')
    assert sha(weights/'config.json')==profiles['checkpoint_config_sha256']
    assert sha(weights/'model.safetensors.index.json')==profiles['checkpoint_index_sha256']
    runtime=weights.parent/'biohub-esm'
    head=subprocess.check_output(['git','-C',runtime,'rev-parse','HEAD'],text=True).strip()
    assert head==profiles['runtime_commit']
    for name,digest in profiles['runtime_source_sha256'].items():
        assert sha(runtime/name)==digest,name
    for name,size in profiles['checkpoint_shards'].items():
        assert (weights/name).stat().st_size==size,name
    for f in ['graft.py','4BYH.pdb','3SGK.pdb','5FJI.pdb','6ZR4.pdb']:
        assert (glycan_template/f).is_file(),glycan_template/f
    for manifest in ('SHA256SUMS','worker-SHA256SUMS'):
        subprocess.run(['sha256sum','-c','--quiet',manifest],cwd=work,check=True)
    for file in (work/'fold-paper.py',inference/'predict.py'):
        compile(file.read_text(),str(file),'exec')
    selection=(work/config['profile_decision']).resolve()
    chosen=json.loads(selection.read_text())[target] if selection.is_file() else None
    if chosen:
        assert chosen['profile'] in profiles['profiles']
    return dict(profile_decision=chosen,profile_decision_path=str(selection),
                profile_decision_sha256=sha(selection) if chosen else None,
                seeds=[screen,*holdouts],predictions_started=False,target_msa_sha256=sha(target_msa),
                runtime_commit=head,selected_count=len(ids))


def run(args,log,gpu=False,**env):
    start=time.monotonic()
    outcome='failed'
    try:
        with log.open('a') as stream:
            subprocess.run([sys.executable,'-u',*map(str,args)],cwd=work,check=True,
                           stdout=stream,stderr=subprocess.STDOUT,env=dict(os.environ,**env))
        outcome='complete'
    finally:
        with (work/'timings.jsonl').open('a') as stream:
            stream.write(json.dumps(dict(log=str(log.relative_to(work)),gpu=gpu,time_utc=timestamp(),
                seconds=round(time.monotonic()-start,3),outcome=outcome))+'\n')


def nominate(folds):
    assert set(folds)==set(ids)
    passing={cid for cid in ids if folds[cid]['passed']}
    reason='no_fold_pass'
    picks=[]
    for field in ('preferred_pair','fallback_pair'):
        pair=config[field]
        if set(pair)<=passing:
            picks=pair
            reason=f'{field}: both chemistries passed the same monomer gate'
            break
    if not picks and passing:
        scores={r['id']:r['mpnn']['geom_mean'] for r in selected}
        picks=[max(passing,key=lambda cid:(scores[cid],cid))]
        reason='no matched pair passed; one surviving fold with highest dual-conformation sequence support'
    result=dict(nominations=picks,reason=reason,monomer_pass=sorted(passing),
                monomer_failed=sorted(set(ids)-passing),full_complex_cap=config['max_nominations'])
    assert len(picks)<=config['max_nominations']
    dump(work/'nominations.json',result)
    return picks


def directory(seed,cid):
    return inference/f'seed{seed}'/cid


def check_result(seed,cid,profile_name):
    d=directory(seed,cid)
    result=d/'result.json'
    if not result.exists():
        return False
    expected=profiles['profiles'][profile_name]
    r=json.loads(result.read_text())
    assert (r['id'],r['seed'],r['protocol'],r['samples'])==(cid,seed,profile_name,1),result
    assert r['loops']==expected['loops'] and r['sampling_steps']==expected['schedule_entries'],result
    assert r['executed_sampling_steps']==expected['executed_steps'] and not r['templates'],result
    assert r['gpu']==profiles['device'] and r['binder_msa']=='query only',result
    assert r['msa_sha256']==sha(target_msa),result
    for file in ('model.pdb','model.cif','confidence-native.npz','model_10_10.txt','schedule-trace.json'):
        assert (d/file).stat().st_size>0,d/file
    return True


def refold(seed,cids,profile_name):
    waiting=[cid for cid in cids if not check_result(seed,cid,profile_name)]
    if waiting:
        run([inference/'predict.py',weights,*waiting],work/f'complex-seed{seed}.log',True,
            ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json',ESM_BRIDGE_PROFILE=profile_name)
    assert all(check_result(seed,cid,profile_name) for cid in cids)


def compact_directions(d,raw):
    values=io['scores'](raw,target)
    ref_score=values.copy()
    # Verify score invariance under circular TL1A chain relabeling.
    permutation=np.r_[np.arange(180,360),np.arange(360,540),np.arange(180),np.arange(540,len(raw))]
    rotated=io['scores'](raw[np.ix_(permutation,permutation)],target)
    assert all(abs(rotated[k]-values[k])<1e-10 for k in scope)
    assert rotated['A_to_D']==values['B_to_D']
    # Validate each direction against the pinned asymmetric result.
    split=[l.split() for l in (d/'model_10_10.txt').read_text().splitlines()]
    for p in split:
        if len(p)>5 and p[4]=='asym' and 'D' in p[:2] and set(p[:2])<=set('ABCD'):
            k=f'{p[0]}_to_{p[1]}'
            assert abs(values[k]-float(p[5]))<1e-6,(k,values[k],p[5])
            block=raw[540:,180*'ABC'.index(p[1]):180*('ABC'.index(p[1])+1)] if p[0]=='D' else raw[180*'ABC'.index(p[0]):180*('ABC'.index(p[0])+1),540:]
            ref_score[f'{k}_n_PAE_lt10']=int((block<10).sum())
            ref_score[f'{k}_min_PAE_A']=float(block.min())
    return ref_score


def observation(seed,cid):
    d=directory(seed,cid)
    model=d/'model.pdb'
    with np.load(d/'confidence-native.npz') as z:
        raw=z['pae_angstrom']
        assert raw.shape==(620,620) and np.isfinite(raw).all()
    directions=compact_directions(d,raw)
    coords,_,clashes=review['read'](model)
    structure=review['parser'].get_structure('model',model)[0]
    geom=properties['model_geometry'](structure,'all_heavy')
    return dict(id=cid,seed=seed,source=str(d.relative_to(work)),hard_clashes=clashes,
                directional_scores=directions,geometry=geom),coords


def check_n133(seed,cid,d):
    f=glycan_template/'graft.py'
    script=f.read_text()
    expected='for seed in [46,54]:'
    assert script.count(expected)==2
    script=script.replace(expected,f'for seed in [{seed}]:')
    model=str(directory(seed,cid)/'model.pdb')
    lines=script.splitlines()
    i=next(j for j,line in enumerate(lines) if line.startswith('    source=Path('))
    lines[i]=f'    source=Path({model!r})'
    for fid in ('4BYH','3SGK','5FJI','6ZR4'):
        source=glycan_template/f'{fid}.pdb'
        link=d/source.name
        if link.is_symlink():
            assert link.resolve()==source.resolve()
        else:
            assert not link.exists()
            link.symlink_to(source)
    local=d/'graft.py'
    local.write_text('\n'.join(lines)+'\n')
    run([local],d/'graft.log')
    joint=json.loads((d/f'expanded-seed{seed}-joint.json').read_text())
    rows=json.loads((d/'clash-panel-expanded.json').read_text())
    stats={}
    for chain in 'ABC':
        trials=[r for r in rows if r['chain']==chain and r['seed']==seed]
        assert trials and chain in joint['representatives']
        compatible=[r for r in trials if r['target_clashes']==r['binder_clashes']==0]
        stats[chain]=dict(tested=len(trials),compatible=len(compatible),
            compatibility_fraction=len(compatible)/len(trials),
            closest_compatible_A=min((r['nearest_binder_A'] for r in compatible),default=None))
    joint_distances=joint['glycan_glycan_min_distance_A']
    representative_hard_overlap=any(x<1.5 for x in joint_distances.values())
    return dict(per_chain=stats,passed=all(x['compatible']>0 for x in stats.values()) and not representative_hard_overlap,
                representative_hard_overlap=representative_hard_overlap,
                jointly_reported_min_A=joint_distances,
                conformer_source_sha256={x.name:sha(x) for x in [f,*[d/k for k in ('4BYH.pdb','3SGK.pdb','5FJI.pdb','6ZR4.pdb')]]},
                status='geometric_compatibility_only_glycoform_and_occupancy_unverified')


def review_one(seed,cid,lead,lead_coords,template_coords,screen_coords=None):
    candidate,coords=observation(seed,cid)
    same=io['pose'](lead_coords,coords)
    template=io['pose'](template_coords,coords)
    across=io['pose'](screen_coords,coords) if screen_coords is not None else None
    stable=bool(candidate['hard_clashes']==0 and same['pose_pass'] and template['pose_pass']
                and (not across or across['pose_pass']))
    differences={key:candidate['directional_scores'][key]-lead['directional_scores'][key] for key in scope}
    gain=differences['best_pair_min']>=config['minimum_paired_gain']
    comparable=differences['best_pair_min']>=-config['maximum_allowed_paired_loss']
    cg=candidate['geometry']['isolated_binder']
    pg=lead['geometry']['isolated_binder']
    hd=cg['hydrophobic_pct']-pg['hydrophobic_pct']
    patch=lambda x:x['largest_patch']['area_A2'] if x['largest_patch'] else 0
    pd=patch(cg)-patch(pg)
    backup=comparable and hd<0.0 and pd<=0.0
    reasons=[]
    if gain:
        reasons.extend(key for key in scope[1:] if differences[key]<-config['maximum_allowed_paired_loss'])
    lanes=['score'] if gain and not reasons and stable else []
    if gain and reasons and stable:
        lanes.append('score_aggregation_sensitive')
    if backup and stable:
        lanes.append('property')
    n133=None
    out=work/'reviews'/f'seed{seed}'/cid
    out.mkdir(parents=True,exist_ok=True)
    if lanes:
        try:
            n133=check_n133(seed,cid,out)
        except (subprocess.CalledProcessError,OSError,ValueError,KeyError,AssertionError) as exc:
            n133=dict(status='check_failed',error=str(exc),passed=False)
        if not n133['passed']:
            lanes.clear()
    result=dict(candidate=candidate,matched_parent=lead,relative_scores=differences,stable_pose=stable,
                pose_vs_parent=same,pose_vs_template=template,pose_vs_screen=across,hydrophobic_SASA_delta_pp=hd,
                largest_patch_delta_A2=pd,aggregation_conflicts=reasons,lanes_after_checks=lanes,N133=n133)
    dump(out/'review.json',result)
    return result,coords


def execute(preflight_record):
    decision=preflight_record['profile_decision']
    if not decision:
        raise RuntimeError(f"Authoritative TL1A profile is pending: {preflight_record['profile_decision_path']}")
    profile_name=decision['profile']
    cfg_path=work/'worker-config.json'
    runtime_config=dict(config,profile=profile_name,profile_decision=decision,
                        profile_decision_sha256=preflight_record['profile_decision_sha256'])
    if cfg_path.exists():
        assert json.loads(cfg_path.read_text())==runtime_config,'Profile pin changed on retry'
    else:
        dump(cfg_path,runtime_config)
    state('monomer_fold',profile=profile_name,variant_ids=ids)
    run([work/'fold-paper.py',weights],work/'fold.log',True)
    folds=json.loads((work/f'fold-{profile_name}'/'results.json').read_text())
    nominations=nominate(folds)
    reviews={}
    flags={}
    sensitive=set()
    actual=[]
    template=review['read'](panel[parent]['source'])[0]
    screen_coords={}
    for seed in [screen,*holdouts]:
        queued=nominations if seed==screen else [cid for cid in nominations if flags.get(cid)]
        if not queued:
            break
        state('paired_complex',profile=profile_name,seed=seed,variant_ids=queued,control=parent)
        refold(seed,[parent,*queued],profile_name)
        lead,lead_coords=observation(seed,parent)
        actual.append(seed)
        for cid in queued:
            result,new_coords=review_one(seed,cid,lead,lead_coords,template,screen_coords.get(cid))
            reviews[f'{seed}:{cid}']=str((work/'reviews'/f'seed{seed}'/cid/'review.json').relative_to(work))
            labels=set(result['lanes_after_checks'])
            if 'score_aggregation_sensitive' in labels:
                labels.remove('score_aggregation_sensitive')
                labels.add('score')
                if seed in holdouts:
                    sensitive.add(cid)
            if seed==screen:
                screen_coords[cid]=new_coords
                flags[cid]=labels
            else:
                flags[cid]&=labels
    backed={}
    pending={}
    if all(seed in actual for seed in holdouts):
        for cid,lanes in flags.items():
            if all(f'{seed}:{cid}' in reviews for seed in holdouts):
                granted=set(lanes)
                if 'score' in granted and cid in sensitive:
                    granted.remove('score')
                    pending[cid]=['score_aggregation_sensitive']
                if granted:
                    backed[cid]=sorted(granted)
    outcomes=dict(stage='complete',target=target,profile=profile_name,profile_decision=decision,
                  generated=len(ids),monomer_pass=sum(x['passed'] for x in folds.values()),
                  nominations=nominations,run_seeds=actual,holdout_seeds=holdouts,
                  both_holdouts_support=backed,aggregation_sensitive_review=pending,review_paths=reviews,
                  official_match='unverified',registered=False,changed_draft=False,submitted=False)
    files=[work/'worker-config.json',work/'nominations.json',work/f'fold-{profile_name}'/'results.json']
    for key,file in reviews.items():
        s,cid=key.split(':',1)
        files.append(work/file)
        for who in [cid,parent]:
            files.extend(directory(int(s),who)/name for name in
                ('result.json','model.pdb','confidence-native.npz','schedule-trace.json'))
        files.extend((work/file).parent.glob('expanded-seed*-joint.json'))
    final=work/'final-decision.json'
    dump(final,outcomes)
    files.append(final)
    (work/'result-SHA256SUMS').write_text(''.join(f"{sha(p)}  {p.relative_to(work)}\n" for p in sorted(set(files))))
    state('complete',profile=profile_name,nominations=nominations,run_seeds=actual,confirmed=backed)
    print(json.dumps(outcomes),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--validate-only',action='store_true')
    ns=parser.parse_args()
    try:
        initial=preflight()
        dump(work/'gpu-preflight.json',initial)
        if ns.validate_only:
            print(json.dumps(initial),flush=True)
        else:
            execute(initial)
    except Exception as e:
        if not ns.validate_only:
            state('failed',error=str(e),type=type(e).__name__)
        raise

from pathlib import Path
import csv
import json
import sys
import numpy as np

work = Path(__file__).resolve().parent
evaluations = work.parents[1]
archives = evaluations/'two-track-symmetry-review-20261125'
config = json.loads((work/'profiles.json').read_text())

context = {'__file__': str(archives/'review-waves.py')}
exec((archives/'review-waves.py').read_text().split('pdirs=')[0],context)
context['E'] = evaluations

def score(block):
    good = block < 10
    n = good.sum(axis=1)
    d0 = np.maximum(1,1.24*np.cbrt(np.maximum(n,19)-15)-1.8)
    return float(((good/(1+(block/d0[:,None])**2)).sum(axis=1)/np.maximum(n,1)).max())

def scores(pae, target):
    length = 180 if target=='TL1A' else 219
    chains = 'ABC' if target=='TL1A' else 'A'
    offset = length*len(chains)
    values = {}
    for index, chain in enumerate(chains):
        sl = slice(length*index,length*(index+1))
        values[f'{chain}_to_D'] = score(pae[sl,offset:])
        values[f'D_to_{chain}'] = score(pae[offset:,sl])
        values[f'{chain}D_min'] = min(values[f'{chain}_to_D'],values[f'D_to_{chain}'])
    pairs = [values[f'{chain}D_min'] for chain in chains]
    values.update(best_pair_min=max(pairs),worst_pair_min=min(pairs),
                  merged_min=min(score(pae[:offset,offset:]),score(pae[offset:,:offset])))
    return values

def pose(first, second):
    maps = context['metrics'](first,second)
    physical = [m for m in maps if m['target_core_rmsd_A']<=3]
    fit = min(physical,key=lambda m:(-m['contact_jaccard'],m['binder_pose_rmsd_A'])) if physical else min(
        maps,key=lambda m:m['target_core_rmsd_A'])
    return dict(**fit,all_maps=maps,pose_pass=bool(physical and fit['binder_pose_rmsd_A']<=3
                and fit['contact_jaccard']>=.60))

def causes(score_row,model,target):
    arrays=context['read'](model)[0]
    return score_row,arrays

def input_path(target,seed,cid,profile):
    if profile=='paper_schedule':
        return work/target/f'seed{seed}'/cid
    if seed==59:
        archive=archives
    elif seed==56:
        archive=evaluations/'two-track-surface-followup-20261125'
    else:
        raise ValueError(seed)
    return archive/target/'refold'/f'seed{seed}'/cid

def read(target,seed,cid,profile):
    d=input_path(target,seed,cid,profile)
    result=json.loads((d/'result.json').read_text())
    expected=config['profiles'][profile]
    assert (result['loops'],result['sampling_steps'],result['seed'])==(expected['loops'],expected['schedule_entries'],seed)
    assert result['gpu']==config['device'] and result['samples']==1 and not result['templates']
    if profile=='paper_schedule':assert result['executed_sampling_steps']==expected['executed_steps']
    raw=np.load(d/'confidence-native.npz')['pae_angstrom']
    assert np.isfinite(raw).all()
    signature=scores(raw,target)
    if target=='TL1A':
        labels=np.r_[np.arange(180,360),np.arange(360,540),np.arange(180),np.arange(540,len(raw))]
        changed=scores(raw[np.ix_(labels,labels)],target)
        assert all(abs(changed[k]-signature[k])<1e-10 for k in ('best_pair_min','worst_pair_min','merged_min'))
        assert changed['A_to_D']==signature['B_to_D']
    else:
        assert signature['best_pair_min']==signature['worst_pair_min']==signature['merged_min']
    coords,hydro,clash=context['read'](d/'model.pdb')
    return dict(**signature,hydrophobic_SASA_pct=hydro,clashes=clash,msa_sha256=result['msa_sha256'],
                source=str(d.relative_to(evaluations))),coords

def tier(delta):
    return 'gain' if delta>=.02 else 'loss' if delta<-.02 else 'near'

def review(target, seed):
    parent, backup = config['bridge_ids'][target]
    versions = {}
    motions = {}
    ref_coordinates={}
    for name in ('history','paper_schedule'):
        entries = {}
        poses = {}
        for cid in (parent,backup):
            entries[cid],poses[cid]=read(target,seed,cid,name)
        differences={k:entries[backup][k]-entries[parent][k] for k in ('best_pair_min','worst_pair_min','merged_min')}
        versions[name]=dict(models=entries,backup_vs_primary=differences,backup_pose_vs_primary=pose(poses[parent],poses[backup]))
        ref_coordinates[name]=poses
    for cid in (parent,backup):
        assert versions['history']['models'][cid]['msa_sha256']==versions['paper_schedule']['models'][cid]['msa_sha256']
        motions[cid]=pose(ref_coordinates['history'][cid],ref_coordinates['paper_schedule'][cid])
    reasons=[]
    h=versions['history']['backup_vs_primary']
    p=versions['paper_schedule']['backup_vs_primary']
    for metric in ('best_pair_min','worst_pair_min','merged_min') if target=='TL1A' else ('best_pair_min',):
        if tier(h[metric])!=tier(p[metric]):
            reasons.append(f'{metric}: paired decision crossed a 0.020 boundary')
    for cid,movement in motions.items():
        if not movement['pose_pass']:reasons.append(f'{cid}: pose changed between profiles')
    return dict(target=target,seed=seed,versions=versions,motion_between_protocols=motions,
                requires_second_seed=bool(reasons),reasons=reasons)

if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv)>1 else 59
    targets=sys.argv[2:] or list(config['bridge_ids'])
    outcome=[]
    for target in targets:
        result=review(target,seed)
        outcome.append(result)
        print(target,seed,
              {profile: {k:round(v,4) for k,v in row['backup_vs_primary'].items()}
               for profile,row in result['versions'].items()},result['reasons'])
    (work/f'decisions-seed{seed}.json').write_text(json.dumps(outcome,indent=2)+'\n')

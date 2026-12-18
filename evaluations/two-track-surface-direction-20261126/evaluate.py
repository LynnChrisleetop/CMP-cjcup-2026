import csv
import json
import os
import sys
import subprocess
from pathlib import Path
import numpy as np
import common as c

work=Path(sys.argv[1]).resolve()
track=sys.argv[2]
mode=sys.argv[3]
assert mode in ('history','interface','independent','property')
profile=c.plan['primary_profile'][track]
screen=c.plan['screen_seed']
holds=c.plan['holdout_seeds']
ids=c.read(work/'panel.json')
sources={row['id']:row for row in ids}
registry={x['candidate_id']:x for x in csv.DictReader((c.project/'registry/candidates.tsv').open(),delimiter='\t')}
extra_file=work/'extra-controls.json'
extra_controls=c.read(extra_file) if extra_file.is_file() else []
assert isinstance(extra_controls,list) and all(name in registry for name in extra_controls)
latest={
    'TL1A':'tl_prospective_fixed_2',
    'IL7RA':'il7_long_design_7_1',
}
def phase(stage, **extras):
    c.dump(work/'evaluation-state.json',dict(stage=stage,track=track,mode=mode,**extras))

def sasa(path):
    scope = {'__file__': str(geometry_analysis)}
    code=geometry_analysis.read_text().split('\nif __name__',1)[0]
    exec(compile(code,str(geometry_analysis),'exec'),scope)
    a=scope['sasa'](c.load_model(path))[0]['isolated_binder']
    p=a['largest_patch']
    return dict(pct=a['hydrophobic_pct'],patch_area_A2=p['area_A2'] if p else 0.)

def choose(rows, folds, cap):
    # The generator may provide a ranking already based on its geometry checks.
    kept=[]
    for u in rows:
        if mode!='history' and not folds.get(u['id'],{}).get('passed'):continue
        family=u.get('backbone',u['id'])
        if mode=='independent' and any(x.get('backbone',x['id'])==family for x in kept):
            continue
        kept.append(u)
    return kept[:cap]

def historical_ref(row):
    return row.get('source') or row['archived_models'][sorted(row['archived_models'],key=int)[0]]

def control_from_sibling(seed, name):
    dest=work/'inference'/f'seed{seed}'/name
    if dest.exists():return
    for folder in sorted(c.root.glob('**/inference')):
        if folder==dest.parent.parent:continue
        source=folder/f'seed{seed}'/name
        if not (source/'result.json').is_file():continue
        data=c.read(source/'result.json')
        if data['protocol']!=profile:continue
        try:c.observation(source,track,name,seed,profile,sequences[name])
        except (AssertionError,KeyError,FileNotFoundError):continue
        dest.parent.mkdir(exist_ok=True,parents=True)
        dest.symlink_to(source.resolve(),target_is_directory=True)
        return

def mask_for(row):
    value=row.get('epitope_core_1based') or row.get('fixed_core_positions1')
    if value:
        return np.array(value)-1
    if track=='IL7RA' and row.get('alignment_core_uniprot'):
        return np.array(row['alignment_core_uniprot'])-21
    return None

def compatible_pose(seed, row, coords, reference):
    mask=mask_for(row)
    own=c.design_pose(reference,coords,track,mask)
    repeat=c.design_pose(scanned[row['id']],coords,track,mask) if seed!=screen else None
    return own,repeat

def active_as_json(active):
    return {key: sorted(value) for key,value in active.items()}

geometry_analysis=c.previous/'diagnostics/archive-diagnostics.py'
try:
    phase('preparing',planned=len(ids))
    if not ids:
        c.dump(work/'decisions.json',dict(stage='complete',status='no_geometry_nominees',
                                        planned=0,observations=[],qualified=[]))
        phase('complete',status='no_geometry_nominees')
        raise SystemExit(0)
    seen=set()
    unique=[]
    for row in ids:
        cid=row['id']
        seq=row.get('sequence') or registry[cid]['sequence']
        assert 40<=len(seq)<=100 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY') and seq not in seen
        seen.add(seq)
        unique.append(dict(row,sequence=seq,source=historical_ref(row)))
    folds={}
    if mode!='history':
        c.dump(work/'panel.json',unique)
        phase('monomer',candidate_count=len(unique))
        env=dict(os.environ,PYTHONPATH=str(c.calibration/'biohub-esm'),HF_HUB_OFFLINE='1',
                            OMP_NUM_THREADS='4',CUDA_VISIBLE_DEVICES='0')
        with (work/'monomer.log').open('a') as log:
            subprocess.run([sys.executable,'-u',str(c.root/'monomer.py'),str(work),track],
                          cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        folds=c.read(work/'monomer/results.json')
    picked=choose(unique,folds,cap=2)
    c.dump(work/'nominations.json',picked)
    sequences={name:registry[name]['sequence'] for name in extra_controls}
    for row in picked:
        pid=row.get('parent') or latest[track]
        row['parent']=pid
        sequences[pid]=registry[pid]['sequence']
        sequences[row['id']]=row['sequence']
    if picked:
        c.publish_inputs(track,work,sequences)
    references={x['id']:c.design_coordinates(x,track) for x in picked}
    active={x['id']:{'independent'} if mode=='independent' else {'score','property'} for x in picked}
    observations=[]
    models=[]
    scanned={}
    planned=[]
    for seed in ((screen,) if '--screen-only' in sys.argv else (screen,*holds)):
        here=[row for row in picked if active[row['id']]]
        if not here:break
        parents=list(dict.fromkeys([*(row['parent'] for row in here),*extra_controls]))
        names=[*parents,*[r['id'] for r in here]]
        for name in parents:control_from_sibling(seed,name)
        phase('complex',seed=seed,candidates=[r['id'] for r in here],active_lanes=active_as_json(active))
        got=c.run(seed,names,track,work)
        planned.append(seed)
        props={}
        for name,(x,coords) in got.items():
            models.append(x)
            props[name]=sasa(c.evaluations/x['source']/'model.pdb')
        for row in here:
            cid=row['id']
            parent=row['parent']
            x,coords=got[cid]
            y,own_parent=got[parent]
            own,repeat=compatible_pose(seed,row,coords,references[cid])
            deltas=c.score_deltas(x,y)
            delta=deltas['best_pair_min']
            contradictions=track=='TL1A' and min(deltas.values())<-.02
            p=props[cid]
            q=props[parent]
            stable=own['passed'] and (not repeat or repeat['passed']) and not x['hard_overlaps']
            step=set()
            if stable:
                if mode=='independent' and x['scores']['best_pair_min']>=max(c.plan['rules']['independent_primary_min'][track], y['scores']['best_pair_min']-c.plan['rules']['independent_parent_max_loss']):
                    step.add('independent')
                if mode!='independent':
                    if delta>=(0 if seed==screen else c.plan['gain_each_holdout']) and not contradictions:
                        step.add('score')
                    if delta>=-c.plan['score_tolerance_each_holdout'] and not contradictions and p['pct']<q['pct'] and p['patch_area_A2']<=q['patch_area_A2']:
                        step.add('property')
            active[cid]&=step
            if seed==screen:scanned[cid]=coords
            row=dict(candidate=cid,parent=parent,seed=seed,delta=deltas,pose_to_source=own,
                     pose_to_screen=repeat,target_chain_contradiction=contradictions,hard_overlaps=x['hard_overlaps'],
                     candidate_props=p,parent_props=q,remaining_lanes=sorted(active[cid]))
            observations.append(row)
        c.dump(work/'observations.json',observations)
        c.dump(work/'model-records.json',models)
    passed=[dict(id=x,lanes=sorted(lanes)) for x,lanes in active.items() if lanes and all(n in planned for n in holds)]
    c.dump(work/'decisions.json',dict(stage='complete',track=track,mode=mode,profile=profile,
           draft_promotion_requires_additional_properties=True,planned=len(ids),nominated=len(picked),
           ran_seeds=planned,observations=observations,qualified=passed))
    phase('screen_complete' if '--screen-only' in sys.argv else 'complete',qualified=passed,ran_seeds=planned)
except Exception as exc:
    phase('failed',error=str(exc))
    raise

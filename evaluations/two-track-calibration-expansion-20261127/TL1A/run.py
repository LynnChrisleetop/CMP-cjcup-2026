from pathlib import Path
import csv
import os
import sys
import subprocess

work = Path(__file__).resolve().parent
evaluations = work.parents[1]
sys.path.insert(0,str(evaluations/'two-track-surface-direction-20261126'))
import common as c

plan = c.read(work/'archive-plan.json')
seeds = [plan['screen_seed'],*plan['holdout_seeds']]
profile = plan['profile']
selected = {q['id']:q for q in plan['candidates']}
all_ids = list(dict.fromkeys([*plan['controls'],*selected]))
registry = {r['candidate_id']:r for r in csv.DictReader((c.project/'registry/candidates.tsv').open(),delimiter='\t')}
seqs={i:registry[i]['sequence'] for i in plan['controls']} | {i:x['sequence'] for i,x in selected.items()}
ref = {}
for i,q in selected.items():
    path=c.project/q['source']
    assert c.sha(path)==q['design_reference_sha256']
    ref[i]=c.design_coordinates(dict(id=i,source=str(path),binder_chain=q['binder_chain']),'TL1A')
out=work/'archive-complex'
out.mkdir(exist_ok=True)
c.publish_inputs('TL1A',out,seqs)
props_path=c.previous/'diagnostics/archive-diagnostics.py'
scope={'__file__':str(props_path)}
exec(compile(props_path.read_text().split('\nif __name__',1)[0],str(props_path),'exec'),scope)
def properties(row):
    model=c.load_model(evaluations/row['source']/'model.pdb')
    a=scope['sasa'](model)[0]['isolated_binder']
    return dict(pct=a['hydrophobic_pct'],patch_A2=a['largest_patch']['area_A2'] if a['largest_patch'] else 0.)

def pose_gate(x):
    return x['binder_rmsd_A']<=plan['max_binder_RMSD_A'] and x['jaccard']>=plan['min_contact_jaccard'] and x['target_rmsd_A']<=3

def phase(stage,**fields):
    c.dump(work/'archive-state.json',dict(stage=stage,pid=os.getpid(),**fields))

records = []
observations = []
active = []
folds = {}
screen_coords = {}
ran = []
try:
    phase('monomer',seed=seeds[0],nominees=list(selected))
    panel=[dict(x,source=str(c.project/x['source'])) for x in selected.values()]
    c.dump(out/'panel.json',panel)
    mono=out/'monomer-entry.py'
    prefix=('import sys\nfrom pathlib import Path\n'+f'sys.path.insert(0,{str(c.root)!r})\n'+
            'import common as c\n'+f'c.plan["screen_seed"]={seeds[0]}\n')
    mono.write_text(prefix+(c.root/'monomer.py').read_text())
    env=dict(os.environ,PYTHONPATH=str(c.calibration/'biohub-esm'),HF_HUB_OFFLINE='1',
             CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4')
    with (out/'monomer.log').open('a') as log:
        subprocess.run([sys.executable,'-Bu',str(mono),str(out),'TL1A'],env=env,
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    folds=c.read(out/'monomer/results.json')
    active=[i for i in selected if folds[i]['passed']]
    for seed in seeds:
        if not active:
            break
        required=list(dict.fromkeys([selected[i]['comparator'] for i in active]+active))
        phase('running',seed=seed,active=active)
        models = c.run(seed,required,'TL1A',out,profile)
        current={}
        for ident,(base, coords) in models.items():
            row={**base,'properties':properties(base)}
            current[ident]=row
        proceed=[]
        for ident in active:
            q=selected[ident]
            row,coords=current[ident],models[ident][1]
            control=current[q['comparator']]
            structural=c.design_pose(ref[ident],coords,'TL1A')
            if seed==seeds[0]:
                screen_coords[ident]=coords
                repeat=None
            else:
                repeat=c.design_pose(screen_coords[ident],coords,'TL1A')
            bound=pose_gate(structural) and (repeat is None or pose_gate(repeat))
            delta=c.score_deltas(row,control)
            changes={k:row['properties'][k]-control['properties'][k] for k in row['properties']}
            if q['lane']=='independent':
                merits=row['scores']['best_pair_min']>=plan['independent_absolute_floor']
            else:
                tolerance=plan['property_max_score_loss']
                merits=min(delta.values())>=-tolerance and changes['pct']<0 and changes['patch_A2']<=0
            passed=bool(bound and merits and not row['hard_overlaps'])
            observed=dict(id=ident,seed=seed,comparison=q['comparator'],lane=q['lane'],design_pose=structural,
                          repeat_pose=repeat,score_delta=delta,property_delta=changes,passed=passed,
                          pose_pass=bound,merit_pass=merits,hard_overlap=row['hard_overlaps'])
            row['observation']=observed
            observations.append(observed)
            if passed:
                proceed.append(ident)
        for ident,row in current.items():
            row.update(candidate_id=ident,config_path=str(work/'archive-plan.json'),config_sha256=c.sha(work/'archive-plan.json'),
                       exit_status=0,version=c.profiles['runtime_commit'])
            summary=evaluations/row['source']/'portfolio-record.json'
            row['summary_path']=str(summary)
            c.dump(summary,row)
            records.append(row)
        ran.append(seed)
        active=proceed
        c.dump(work/'archive-model-records.json',records)
        c.dump(work/'archive-observations.json',observations)
    qualified=active if ran==seeds else []
    # Summaries exist even when all monomers fail.
    c.dump(work/'archive-model-records.json',records)
    c.dump(work/'archive-observations.json',observations)
    phase('complete',predictions=len(records),ran_seeds=ran,qualified=qualified,
          monomer_pass=sum(x['passed'] for x in folds.values()),exit_status=0)
except Exception as exc:
    phase('failed',active=active,error=str(exc),exit_status=1)
    raise

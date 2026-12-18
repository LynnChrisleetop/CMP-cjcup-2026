from pathlib import Path
import csv,os,sys,subprocess
import numpy as np

work=Path(__file__).resolve().parent
evaluations=work.parents[2]
sys.path.insert(0,str(evaluations/'two-track-surface-direction-20261126'))
import common as c

plan=c.read(work/'inference-plan.json')
target='TL1A'
profile=plan['profile']
seed=plan['screen_seed']
control=plan['control']
candidates=c.read(work/'inference-panel.json')
results_dir=work/'complex'
results_dir.mkdir(exist_ok=True)
def phase(s,**k):
    c.dump(work/'inference-state.json',dict(stage=s,pid=os.getpid(),**k))
phase('preparing',n_candidates=len(candidates))
if not candidates:
    phase('complete',qualified=[],model_count=0,reason='no candidates passed independent geometry and inverse-folding screens')
    raise SystemExit(0)
val={r['id']:r for r in candidates}
for i,r in val.items():
    assert c.sha(Path(r['source']))==r['design_reference_sha256']
    assert c.seq(c.load_model(Path(r['source']))[r['binder_chain']])==r['sequence']
c.dump(results_dir/'panel.json',candidates)
reg={r['candidate_id']:r for r in csv.DictReader((c.project/'registry/candidates.tsv').open(),delimiter='\t')}
sequences={control:reg[control]['sequence'],**{i:q['sequence'] for i,q in val.items()}}

# The archived procedure is rerun with preregistered seed and threshold compiled in.
def monomer_program():
    local=results_dir/'monomer-entry.py'
    old=(c.root/'monomer.py').read_text()
    prefix=(
      'import sys\nfrom pathlib import Path\n'
      f'sys.path.insert(0,{str(c.root)!r})\n'
      'import common as c\n'
      f'c.plan["screen_seed"]={seed}\n'
      f'c.plan["primary_profile"][{target!r}]={profile!r}\n'
    )
    old=old.replace('plddt>=70 and rms<=4',f"plddt>={plan['monomer_plddt_min']} and rms<={plan['monomer_own_design_rmsd_max_A']}")
    local.write_text(prefix+old)
    return local

def accepted(p):
    return (p['binder_rmsd_A']<=plan['maximum_binder_rmsd_A'] and p['jaccard']>=plan['minimum_contact_jaccard']
            and p['target_rmsd_A']<=3.0)

rows=[]
screen={}
ran=[]
try:
    env=dict(os.environ,PYTHONPATH=str(c.calibration/'biohub-esm'),HF_HUB_OFFLINE='1',
             CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4')
    phase('monomer',seed=seed,n_candidates=len(candidates))
    with (results_dir/'monomer.log').open('a') as log:
        subprocess.run([sys.executable,'-Bu',str(monomer_program()),str(results_dir),target],
                       env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    folds=c.read(results_dir/'monomer/results.json')
    active=[i for i,q in folds.items() if q['passed']]
    coords={i:c.design_coordinates(r,target) for i,r in val.items()}
    c.publish_inputs(target,results_dir,sequences)
    for current in (seed,*plan['holdout_seeds']):
        if not active:break
        phase('complex',seed=current,active=active)
        got=c.run(current,[control,*active],target,results_dir,profile)
        baseline=got[control][0]
        kept=[]
        for i in active:
            model,pose=got[i]
            own=c.design_pose(coords[i],pose,target)
            repeat=c.design_pose(screen[i],pose,target) if current!=seed else None
            if current==seed:screen[i]=pose
            passes=(accepted(own) and (repeat is None or accepted(repeat)) and not model['hard_overlaps']
                      and model['scores']['best_pair_min']>=plan['independent_absolute_floor'])
            if passes:kept.append(i)
            rows.append(dict(model,candidate_id=i,reference=val[i]['source'],matched_control=baseline,
                             own_pose=own,repeat_pose=repeat,pass_gate=bool(passes),
                             score_delta=c.score_deltas(model,baseline)))
        active=kept
        ran.append(current)
        c.dump(work/'inference-records.json',rows)
    qualified=active if ran==[seed,*plan['holdout_seeds']] else []
    phase('complete',qualified=qualified,ran=ran,monomer_pass=sum(record['passed'] for record in folds.values()),
          candidate_model_count=len(rows),remaining_checks=['glycan','developability','novelty','registry/draft preflight'])
except Exception as exc:
    phase('failed',error=str(exc),finished_seeds=ran)
    raise

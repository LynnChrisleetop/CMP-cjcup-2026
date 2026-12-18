from pathlib import Path
import csv,json,sys
import numpy as np
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
ev=work.parents[2]
sys.path.insert(0,str(ev/'two-track-surface-direction-20261126'))
import common as c

plan=c.read(work/'plan.json')
seed=plan['seed']
parent=plan['parent']
variant=plan['variant']
base=c.read(work.parent/'archive-plan.json')
v=next(i for i in base['candidates'] if i['id']==variant)
ref=c.project/plan['pose_reference']
assert c.sha(ref)==plan['pose_reference_sha256']
model_reference=c.design_coordinates(dict(v,source=str(ref)),'TL1A')
registry={r['candidate_id']:r for r in csv.DictReader((c.project/'registry/candidates.tsv').open(),delimiter='\t')}
sequences={parent:registry[parent]['sequence'],variant:v['sequence']}
c.publish_inputs('TL1A',work,sequences)
c.dump(work/'state.json',dict(stage='running',seed=seed))
source=ev/'two-track-dual-glycan-20261126/TL1A/tail-risk.py'
part=source.read_text().split('def atomic_patch(',1)[1].split('def read(',1)[0]
scope={}
exec(compile('def atomic_patch('+part,str(source),'exec'),globals(),scope)
patch=scope['atomic_patch']
program=c.previous/'diagnostics/archive-diagnostics.py'
props={'__file__':str(program)}
exec(compile(program.read_text().split('\nif __name__',1)[0],str(program),'exec'),props)

try:
    predictions=c.run(seed,[parent,variant],'TL1A',work,plan['profile'])
    records={}
    proposals=[]
    assets=[]
    for name,(model,coords) in predictions.items():
        relative=c.evaluations/model['source']
        pdb=c.load_model(relative/'model.pdb')
        sasa=props['sasa'](pdb)[0]['isolated_binder']
        pose=c.design_pose(model_reference,coords,'TL1A')
        focus={ch:float(np.linalg.norm(pdb['D'][54]['CB'].coord-pdb[ch][117]['OH'].coord)) for ch in 'ABC'}
        model=dict(model,design_pose=pose,atom_patch_by_radius_A2=patch(pdb['D']),
            isolated_hydrophobic_pct=sasa['hydrophobic_pct'],
            max_residue_patch_A2=(sasa['largest_patch'] or {}).get('area_A2',0.),
            lys54_cb_tyr117_oh_A=focus)
        records[name]=model
        output=relative/'diagnostic-record.json'
        c.dump(output,model)
        core=[relative/i for i in ('model.pdb','model.cif','confidence-native.npz','schedule-trace.json','result.json')]
        allfiles=core+[output]
        assets.extend(allfiles)
        rel=lambda p:str(p.relative_to(c.project))
        proposals.append(dict(evaluation_id=f'two-track-calibration-expansion-20261127:TL1A:raw-diagnostic:{name}:{seed}',
            candidate_id=name,evaluator_name='ESMFold2 strict ipSAE_min',
            evaluator_version=c.profiles['runtime_commit'],evaluation_role='prospective_raw_geometry_diagnostic',
            seed=seed,status='completed',summary_path=rel(output),summary_sha256=c.sha(output),
            config_path=rel(work/'plan.json'),artifacts={rel(x):c.sha(x) for x in allfiles}))
    q,p=records[variant],records[parent]
    delta={k:q['atom_patch_by_radius_A2'][k]-p['atom_patch_by_radius_A2'][k] for k in q['atom_patch_by_radius_A2']}
    flags=sorted(delta.values())
    radius='radius_robust_support' if flags[-1]<=0 and flags[0]<0 else (
             'scale_dependent' if flags[0]<0<flags[-1] else 'no_robust_improvement')
    score=c.score_deltas(q,p)
    hydrophobic=q['isolated_hydrophobic_pct']-p['isolated_hydrophobic_pct']
    res_patch=q['max_residue_patch_A2']-p['max_residue_patch_A2']
    gate=plan['raw_gates']
    pose=q['design_pose']
    compatible=q['hard_overlaps']==0 and pose['target_rmsd_A']<=3. and pose['binder_rmsd_A']<=gate['max_RMSD_A'] and pose['jaccard']>=gate['min_contact_Jaccard']
    supports=bool(compatible and min(score.values())>=-gate['max_score_loss_all_aggregations'] and hydrophobic<0 and res_patch<=0)
    evidence=dict(seed=seed,stage='complete',exit_status=0,exact_diagnostic_positive=supports,
                  candidate_raw_hard=q['hard_overlaps'],parent_raw_hard=p['hard_overlaps'],score_delta=score,
                  raw_pose=pose,hydrophobic_fraction_delta_pp=hydrophobic,residue_patch_delta_A2=res_patch,
                  atom_patch_delta_A2=delta,atom_patch_class=radius,records=records,
                  no_draft_change=True,previous_failed_record_retained=True)
    c.dump(work/'branch-summary.json',evidence)
    c.dump(work/'central-evaluation-proposals.json',proposals)
    c.dump(work/'state.json',dict(stage='complete',seed=seed,completed_models=2,exit_status=0,raw_diagnostic_positive=supports))
    assets.extend(work/f for f in ('plan.json','run.py','branch-summary.json','state.json','central-evaluation-proposals.json'))
    (work/'RESULT-SHA256SUMS').write_text(''.join(f'{c.sha(x)}  {x.relative_to(work)}\n' for x in sorted(set(assets))))
except Exception as exc:
    c.dump(work/'state.json',dict(stage='failed',seed=seed,error=str(exc),exit_status=1))
    raise

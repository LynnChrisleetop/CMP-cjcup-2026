from pathlib import Path
import csv,json,os,subprocess,sys
from scipy.spatial.distance import cdist
from Bio.PDB.SASA import ShrakeRupley
import numpy as np

work=Path(__file__).resolve().parent
eval_root=work.parents[2]
sys.path.insert(0,str(eval_root/'two-track-surface-direction-20261126'))
import common as c

plan=c.read(work/'plan.json')
gate=plan['primary_gate']
params=c.project/'registry/candidates.tsv'
registry={r['candidate_id']:r for r in csv.DictReader(params.open(),delimiter='\t')}
controls=plan['controls']
native,fixed2,mechanistic=controls
nominees={r['id']:r for r in plan['nominees']}
sequences={native:registry[native]['sequence'],fixed2:registry[fixed2]['sequence'],
           mechanistic:plan['mechanistic_parent_sequence'],**{i:r['sequence'] for i,r in nominees.items()}}
out=work/'complex'
out.mkdir(exist_ok=True)
seed=plan['screen_seed']
seeds=[seed,*plan['holdout_seeds']]
c.dump(out/'panel.json',[dict(x,source=str(c.project/x['source'])) for x in nominees.values()])
references={}
for ident,x in nominees.items():
    path=c.project/x['source']
    assert c.sha(path)==x['design_reference_sha256']
    references[ident]=c.design_coordinates(dict(x,source=str(path)),'TL1A')
baseline_reader=lambda f:{x.id:c.geometry.ca(x) for x in c.load_model(f)}
reference_parent=baseline_reader(c.project/plan['old_clash_reference_112'])
source=eval_root/'two-track-dual-glycan-20261126/TL1A/tail-risk.py'
code=source.read_text().split('def atomic_patch(',1)[1].split('def read(',1)[0]
scope={}
exec(compile('def atomic_patch('+code,str(source),'exec'),globals(),scope)
patch=scope['atomic_patch']
props_path=c.previous/'diagnostics/archive-diagnostics.py'
props={'__file__':str(props_path)}
exec(compile(props_path.read_text().split('\nif __name__',1)[0],str(props_path),'exec'),props)

def phase(name,**fields):
    c.dump(work/'state.json',dict(stage=name,pid=os.getpid(),**fields))

def monomer():
    script=out/'monomer-entry.py'
    text=('import sys\n'+f'sys.path.insert(0,{str(c.root)!r})\n'+'import common as c\n'+
              f'c.plan["screen_seed"]={seed}\n')
    script.write_text(text+(c.root/'monomer.py').read_text())
    env=dict(os.environ,PYTHONPATH=str(c.calibration/'biohub-esm'),HF_HUB_OFFLINE='1',
             CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4')
    with (out/'monomer.log').open('a') as log:
        subprocess.run([sys.executable,'-Bu',str(script),str(out),'TL1A'],env=env,
            stdout=log,stderr=subprocess.STDOUT,check=True)
    return c.read(out/'monomer/results.json')

def atoms(iterable):
    return [a for a in iterable if a.element not in ('H','D')]

def focus(model,coords):
    aligned=c.design_pose(reference_parent,coords,'TL1A')
    tgt='ABC'[aligned['chain_map'].index('A')]
    local_a=atoms(model['D'][54])
    local_b=atoms(model[tgt][117])
    d=cdist([a.coord for a in local_a],[a.coord for a in local_b])
    i,j=np.unravel_index(d.argmin(),d.shape)
    heavy=atoms(model['D'].get_atoms())
    target=atoms(a for k in 'ABC' for a in model[k].get_atoms())
    d2=cdist([a.coord for a in heavy],[a.coord for a in target])
    sites=[[heavy[i].parent.id[1],heavy[i].name,target[j].parent.parent.id,target[j].parent.id[1],target[j].name,float(d2[i,j])]
           for i,j in zip(*(d2<1.5).nonzero())]
    return dict(chain_map=aligned['chain_map'],reliable=aligned['target_rmsd_A']<=3.0,
                raw_target_chain=tgt,minimum_A=float(d[i,j]),closest_pair=[local_a[i].name,local_b[j].name],
                CB_OH_A=float(np.linalg.norm(model['D'][54]['CB'].coord-model[tgt][117]['OH'].coord)) if 'CB' in model['D'][54] else None,
                hard_pairs=sites,
                residue30_Tyr117_min_A=float(cdist([a.coord for a in atoms(model['D'][30])],
                                                  [a.coord for a in local_b]).min()))

def retains(x):
    return (x['target_rmsd_A']<=3 and x['binder_rmsd_A']<=gate['max_binder_rmsd_A'] and
            x['jaccard']>=gate['minimum_contact_jaccard'])

records=[]
seen=[]
initial={}
try:
    phase('monomer',nominees=list(nominees))
    folds=monomer()
    active=[i for i in nominees if folds[i]['passed']]
    c.publish_inputs('TL1A',out,sequences)
    for current in seeds:
        if not active:break
        phase('complex',seed=current,active=active)
        got=c.run(current,[*controls,*active],'TL1A',out,plan['profile'])
        rows={}
        for ident,(row,coordinates) in got.items():
            model=c.load_model(eval_root/row['source']/'model.pdb')
            facts=props['sasa'](model)[0]['isolated_binder']
            rows[ident]=dict(row,geometry=focus(model,coordinates) if ident!=fixed2 else None,
                properties=dict(total_hydrophobic_pct=facts['hydrophobic_pct'],
                  maximum_residue_patch_A2=(facts['largest_patch'] or {}).get('area_A2',0.),
                  atom_patch_A2_by_radius=patch(model['D'])))
        eligible=[]
        parent=rows[native]
        benchmark=rows[fixed2]
        mechanism=rows[mechanistic]
        for ident in active:
            coords=got[ident][1]
            row=rows[ident]
            pose=c.design_pose(references[ident],coords,'TL1A')
            paired_pose=c.design_pose(got[native][1],coords,'TL1A')
            repeat=c.design_pose(initial[ident],coords,'TL1A') if current!=seed else None
            if current==seed:initial[ident]=coords
            delta=c.score_deltas(row,parent)
            delta_local=c.score_deltas(row,mechanism)
            site=row['geometry']
            raw_ok=row['hard_overlaps']<=gate['max_hard_overlaps']
            base_ok=(retains(pose) and retains(paired_pose) and (repeat is None or retains(repeat)) and
                     raw_ok and min([*delta.values(),*delta_local.values()])>=-gate['max_matched_parent_score_loss'])
            gate_focus=gate.get('raw_focus_min_A')
            focus_ok=site['reliable'] and (gate_focus is None or site['minimum_A']>=gate_focus)
            passed=bool(base_ok and focus_ok)
            row.update(paired_single_k54q_delta=delta_local,paired_tail72_delta=delta,paired_fixed2_delta=c.score_deltas(row,benchmark),
                own_design_pose=pose,matched_parent_pose=paired_pose,holdout_to_screen_pose=repeat,
                focus_gate=focus_ok,raw_gate=raw_ok,passed=passed)
            if passed:eligible.append(ident)
        for ident,row in rows.items():
            record=eval_root/row['source']/'paired-stability-summary.json'
            row.update(summary_path=str(record),config_sha256=c.sha(work/'plan.json'),exit_status=0)
            c.dump(record,row)
            records.append(row)
        seen.append(current)
        active=eligible
        c.dump(work/'model-records.json',records)
    c.dump(work/'model-records.json',records)
    qualified=active if seen==seeds else []
    phase('complete',monomer_pass=sum(bool(folds[i]['passed']) for i in nominees),ran_seeds=seen,
          prediction_count=len(records),qualified=qualified,exit_status=0)
except Exception as exc:
    phase('failed',error=str(exc),completed_seeds=seen,exit_status=1)
    raise

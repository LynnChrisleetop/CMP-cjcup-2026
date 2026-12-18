from pathlib import Path
import sys, json, hashlib, subprocess
r=Path(__file__).resolve().parent
batch=r.parent
project=batch.parents[1]
path_score=batch.parent/'two-track-surface-direction-20261126'
sys.path.insert(0,str(path_score))
import common
import numpy as np
cfg=json.loads((r/'pair-config.json').read_text())
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(p):return str(p.relative_to(project))
subprocess.run([sys.executable,str(r/'pose-audit.py')],check=True)
poses=json.loads((r/'pose-audit.json').read_text())
proposals=[]
rows=[]
for item in cfg['candidates']:
    for condition in cfg['conditions']:
        cid=item['id']
        out=r/'af2-pair'/cid/condition
        summary=out/'summary.json'
        if not summary.exists():continue
        run=json.loads(summary.read_text())
        model=out/'model.pdb'
        conf=out/'confidence.npz'
        if run['status']=='complete':
            pae=np.load(conf)['pae_angstrom']
            scores=common.score_pae(pae,'IL7RA',[('A',219),('D',len(item['sequence']))])
            evidence=poses[cid][condition]
            rows.append(dict(candidate_id=cid,condition=condition,status='complete',scores=scores,geometry=evidence))
        else:
            rows.append(dict(candidate_id=cid,condition=condition,status='failed',error=run.get('error')))
        outputs=[p for p in [summary,out/'settings.json',out/'trace.json',model,conf] if p.exists()]
        proposals.append(dict(evaluation_id=f'{batch.name}:IL7RA:af2-pair:{cid}:{cfg["seed"]}:{condition}',
                 candidate_id=cid,evaluator_name='AF2-Multimer-v3',
                 evaluator_version=cfg['code_version']+' / '+cfg['checkpoint'],
                 evaluation_role='diagnostic_'+condition,seed=cfg['seed'],
                 status='ok' if run['status']=='complete' else 'error',
                 summary_path=rel(summary),config_path=rel(r/'pair-config.json'),
                 summary_sha256=hashfile(summary),artifacts={rel(p):hashfile(p) for p in outputs}))
(r/'pair-outcomes.json').write_text(json.dumps(rows,indent=2)+'\n')
(r/'central-evaluation-proposals.json').write_text(json.dumps(proposals,indent=2)+'\n')
by_key={(x['candidate_id'],x['condition']):x for x in rows}
lead='il7_long_design_7_1'
control=by_key.get((lead,'blind'),{})
base=control.get('scores',{}).get('AD_min')
threshold=max(.55,base-.05) if base is not None else None
decisions=[]
for item in cfg['candidates']:
    cid=item['id']
    comparison={condition:by_key.get((cid,condition)) for condition in cfg['conditions']}
    good=list(comparison.values())
    if not all(x and x['status']=='complete' for x in good):
        decisions.append(dict(candidate_id=cid,classification='incomplete pairing'))
        continue
    mode={}
    for condition,result in comparison.items():
        s=result['scores']['AD_min']
        g=result['geometry']
        clear=g['heavy_atom_pairs_below_1p5A']==0
        recovery=g['binder_fixed_frame_RMSD_A']<=3 and g['contact_Jaccard']>=.60
        n151=g['predicted_glycan']['references']['3DI3']['explicit_glycans_by_chain']['C']
        n182=g['predicted_glycan']['site_N182_hypothetical_radius_clearance_A']
        mode[condition]=dict(scores=result['scores'],design_pose_recovered=recovery,no_hard_heavy_overlaps=clear,N151_reference_clearance_A=n151['nearest_A'],N151_reference_overlap_pairs=n151['atom_pairs_below_2A'],N182_hypothetical_radius_clearance_A=n182,
           passes_AF2_diagnostic_screen=bool(threshold is not None and s>=threshold and recovery and clear))
    blind,guess=mode['blind'],mode['initial_guess']
    if cid==lead:
        classification='control'
    elif guess['passes_AF2_diagnostic_screen'] and not blind['passes_AF2_diagnostic_screen']:
        classification='condition-only target pose locally supported'
    elif blind['passes_AF2_diagnostic_screen']:
        classification='blind AF2 passes diagnostic screen; independent ESMFold2 holdout evidence still required'
    elif guess['design_pose_recovered'] and not blind['design_pose_recovered']:
        classification='condition preserves pose without clearing diagnostic score or geometry'
    else:
        classification='no qualified recovery of design pose'
    decisions.append(dict(candidate_id=cid,AF2_diagnostic_threshold=threshold,condition=mode,classification=classification,formal_promotion=False))
(r/'pair-assessment.json').write_text(json.dumps(decisions,indent=2)+'\n')

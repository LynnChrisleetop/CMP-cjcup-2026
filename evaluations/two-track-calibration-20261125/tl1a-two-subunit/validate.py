import csv
import itertools
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
import screen as geom

sys.path.insert(0,str(geom.bridge))
import review as bridge

root=Path(__file__).resolve().parent
name=sys.argv[1]
work=root/name
settings=json.loads((geom.bridge/'profiles.json').read_text())
calibration=geom.project/'runs/TL1A/esmfold2-calibration-20261120'
reference=settings['bridge_ids'][name][0]
seed61=settings['screen_seed']
holdouts=settings['holdout_seeds']

def status(stage, **fields):
    p=work/'validation-state.tmp'
    p.write_text(json.dumps(dict(stage=stage,**fields),indent=2)+'\n')
    p.replace(work/'validation-state.json')

def write(p,data):
    p.write_text(json.dumps(data,indent=2)+'\n')

def run(file, log, args, extra):
    env=dict(os.environ,PYTHONPATH=str(calibration/'biohub-esm'),OMP_NUM_THREADS='4',
             HF_HUB_OFFLINE='1',CUDA_VISIBLE_DEVICES='0',**extra)
    with (work/log).open('a') as output:
        subprocess.run([sys.executable,'-u',str(file),str(calibration/'weights-xet'),*args],
                       cwd=work,env=env,stdout=output,stderr=subprocess.STDOUT,check=True)

def prepare_panel(reference_seq, nominees, profile):
    code=(geom.bridge/name/'predict.py').read_text().replace(
        'json.loads((root.parent/"profiles.json").read_text())',
        'json.loads(Path(os.environ["ESM_BRIDGE_MANIFEST"]).read_text())')
    code=code.replace('("D", 80)', '("D", len(seq))')
    code=code.replace('list(range(620))', 'list(range(540+len(seq)))')
    code=code.replace('reshape(-1, 620)', 'reshape(-1, 540+len(seq))')
    code=code.replace('pae.shape == (620, 620)', 'pae.shape == (540+len(seqs[name]), 540+len(seqs[name]))')
    (work/'predict.py').write_text(code)
    i=work/'inputs'
    i.mkdir(exist_ok=True)
    for filename in ('target.a3m','target.fasta','ipsae-pinned.py'):
        p=i/filename
        if not p.exists():p.symlink_to((geom.bridge/name/'inputs'/filename).resolve())
    write(i/'sequences.json',{reference:reference_seq,**{x['id']:x['sequence'] for x in nominees}})

def design_coordinates(candidate, target_sequence):
    model=geom.cif.get_structure('d',candidate['source'])[0]
    targets,binder=geom.split(model,name)
    mapped={}
    for chain in targets:
        idx=geom.residue_map(target_sequence,chain)
        coords=np.full((len(target_sequence),3),np.nan)
        values=geom.ca(chain)
        for k,n in idx.items():coords[k]=values[n]
        mapped[candidate['target_output_to_canonical'][chain.id]]=coords
    mapped['D']=geom.ca(binder)
    return mapped

def design_pose(design, predicted):
    chains=tuple(sorted(set(design)-{'D'}))
    if name=='TL1A':
        core=np.arange(16,180)
    else:
        d=json.loads((geom.root.parent/'diagnostics/interface-archive-review.json').read_text())
        core=np.array(d['IL7RA']['epitope_core_indices1'])-1
    outcomes=[]
    for labels in itertools.permutations(chains):
        ac=[];bc=[];contacts_a=set();contacts_b=set()
        for c,k in zip(chains,labels):
            a,b=design[k],predicted[c]
            fixed=core[np.isfinite(a[core]).all(1)]
            assert len(fixed)>30
            ac.append(a[fixed]);bc.append(b[fixed])
            seen=np.where(np.isfinite(a).all(1))[0]
            contacts_a|={(k,int(seen[i]),int(j)) for i,j in zip(*np.where(cdist(a[seen],design['D'])<8))}
            contacts_b|={(k,int(seen[i]),int(j)) for i,j in zip(*np.where(cdist(b[seen],predicted['D'])<8))}
        rot,shift,target_rms=geom.fit(np.concatenate(bc),np.concatenate(ac))
        binder_rms=float(np.sqrt((((predicted['D']@rot+shift-design['D'])**2).sum(1)).mean()))
        overlap=len(contacts_a&contacts_b)/max(1,len(contacts_a|contacts_b))
        outcomes.append(dict(map=''.join(labels),core_RMSD_A=target_rms,binder_RMSD_A=binder_rms,Jaccard=overlap))
    physical=[x for x in outcomes if x['core_RMSD_A']<=3]
    selected=min(physical,key=lambda x:(-x['Jaccard'],x['binder_RMSD_A'])) if physical else min(
        outcomes,key=lambda x:x['core_RMSD_A'])
    return dict(**selected,all_mappings=outcomes,passed=bool(physical and selected['binder_RMSD_A']<=3
                       and selected['Jaccard']>=.60))

def nominate(rows, folds):
    noms=[]
    rejected=[]
    for cand in sorted(rows,key=lambda x:(-x['anchor_contacts'],-x['binder_backbone_burial_A2'],
                                          -folds[x['id']]['plddt'],x['id'])):
        if cand['inferred_historical_family']:
            rejected.append(dict(candidate=cand['id'],reason='known_structure_family'))
            continue
        coords=geom.ca(geom.cif.get_structure('m',cand['source'])[0][cand['binder_chain']])
        if any(geom.similarity(coords,x[1])['aligned_fraction']>=.8 and
                geom.similarity(coords,x[1])['rmsd_A']<=2 for x in noms):
            rejected.append(dict(candidate=cand['id'],reason='same_pilot_structure_family'))
            continue
        noms.append((cand,coords))
    write(work/'lineage-rejections.json',rejected)
    return [x[0] for x in noms[:1]],len(noms)

def evaluate(seed, candidates):
    ids=[reference,*[x['id'] for x in candidates]]
    status('complex_screen' if seed==seed61 else 'complex_holdout',seed=seed,candidates=ids)
    run(work/'predict.py',f'complex-{seed}.log',ids,
        dict(ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json',ESM_BRIDGE_PROFILE=profile,
             ESM_BRIDGE_MANIFEST=str(geom.bridge/'profiles.json')))
    rows=[]; all_coords={}
    for cid in ids:
        f=work/f'seed{seed}'/cid
        data=np.load(f/'confidence-native.npz')['pae_angstrom']
        meta=json.loads((f/'result.json').read_text())
        assert (meta['seed'],meta['protocol'],meta['samples'])==(seed,profile,1)
        assert not meta['templates'] and meta['binder_msa']=='query only'
        scores=bridge.scores(data,name)
        coords,hydro,clash=bridge.context['read'](f/'model.pdb')
        all_coords[cid]=coords
        row=dict(candidate=cid,seed=seed,protocol=profile,**scores,hydrophobic_SASA_pct=hydro,hard_clash=clash,
                 source=str(f.relative_to(geom.evaluation)))
        if cid in designs:
            row['to_design']=design_pose(designs[cid],coords)
            if seed!=seed61:row['to_screen']=bridge.pose(screen_coords[cid],coords)
        rows.append(row)
    ref=rows[0]
    remaining=[]
    for row in rows[1:]:
        cid=row['candidate']
        row['delta_to_lead']={field:row[field]-ref[field] for field in ('best_pair_min','worst_pair_min','merged_min')}
        row['passed']=bool(row['to_design']['passed'] and not row['hard_clash']
            and row['best_pair_min']>=max(.35 if name=='TL1A' else .55,ref['best_pair_min']-.05)
            and (seed==seed61 or row['to_screen']['pose_pass']))
        if row['passed']:remaining.append(next(x for x in candidates if x['id']==cid))
    return rows,remaining,all_coords

try:
    if len(sys.argv)>2:
        dependency=Path(sys.argv[2]).read_text().strip()
        proc=Path('/proc')/dependency/'stat'
        status('queued',dependency=dependency)
        while proc.exists() and proc.read_text().rsplit(')',1)[-1].split()[0]!='Z':time.sleep(5)
    assert (work/'GENERATION_COMPLETE').is_file()
    policy=json.loads((geom.bridge/'profile-decisions.json').read_text())
    profile=policy[name]['profile']
    write(work/'validation-protocol.json',dict(profile=profile,screen=seed61,holdouts=holdouts,
        stable_pose_RMSD_A=3,contact_Jaccard=.6,within_lead=.05,
        max_complete_screen_candidates=1,official_match='unverified'))
    status('geometry')
    generated,selected=geom.new_geometry(name)
    passed=[]
    folds={}
    if selected:
        status('monomer_screen',candidates=len(selected))
        code=(root/'fold-only-template.py').read_text().replace('seed=46',
             f'seed={seed61}').replace('seed(46)',f'seed({seed61})')
        (work/'fold-only.py').write_text(code)
        run(work/'fold-only.py','fold-only.log',[],{})
        folds=json.loads((work/'fold-only/results.json').read_text())
        passed=[row for row in selected if folds[row['id']]['passed']]
    nominees,independent=nominate(passed,folds)
    write(work/'nominees.json',nominees)
    outcomes=[]
    active=nominees
    if nominees:
        reference_seq=json.loads((geom.bridge/name/'inputs/sequences.json').read_text())[reference]
        target_sequence=''.join((geom.bridge/name/'inputs/target.fasta').read_text().splitlines()[1:])
        designs={x['id']:design_coordinates(x,target_sequence) for x in nominees}
        prepare_panel(reference_seq,nominees,profile)
        rows,active,screen_coords=evaluate(seed61,nominees)
        outcomes.extend(rows)
        write(work/'complex-observations.json',outcomes)
        for seed in holdouts:
            if not active:break
            rows,active,unused=evaluate(seed,active)
            outcomes.extend(rows)
            write(work/'complex-observations.json',outcomes)
    write(work/'stage-counts.json',dict(generated_scaffolds=len({x['backbone'] for x in generated}),
         inverse_folded=len(generated),unique=sum(not x['duplicate'] for x in generated),geometry_pass=len(selected),
         monomer_pass=len(passed),novel_families_that_pass_fold=independent,
         new_complex_candidates=len(nominees),complex_evaluations=len(outcomes),
         properties_review_required=[x['id'] for x in active]))
    status('complete',**json.loads((work/'stage-counts.json').read_text()))
except Exception as exc:
    status('failed',error=str(exc))
    raise

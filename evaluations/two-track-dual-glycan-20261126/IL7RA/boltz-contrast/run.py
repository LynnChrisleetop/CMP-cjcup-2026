from pathlib import Path
from collections import Counter
import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import time

work=Path(__file__).resolve().parent
alt=work.parent/os.environ.get('IL7_SOURCE_ARM','route-a')
parent=work.parents[3]
cmd=json.loads((work/'paired-command.json').read_text())
contract=json.loads((work/'alternate-preregister.json').read_text())
spec=importlib.util.spec_from_file_location('alternate_geometry',alt/'collect-px.py')
geom=importlib.util.module_from_spec(spec)
spec.loader.exec_module(geom)
geom.preregister=contract

def put(filename,value):
    q=work/filename
    p=q.with_suffix('.tmp')
    p.write_text(json.dumps(value,indent=2)+'\n')
    p.replace(q)

def run_arm(arm,rec):
    leaf=work/arm
    raw=leaf/'raw/intermediate_designs'
    cached=list(raw.glob('*.cif'))
    marker=leaf/'DESIGN_COMPLETE'
    if marker.exists():
        assert len(cached)==1
        return cached[0]
    if cached:
        raise RuntimeError(f'Unsealed partial design in {arm}; inspect before retry')
    py=Path(rec['check'][1]).parents[1]/'lib/python3.12/site-packages'
    env=dict(os.environ,PYTHONPATH=str(py),CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4',
             HF_HUB_OFFLINE='1',PYTHONDONTWRITEBYTECODE='1')
    with (leaf/'run.log').open('a') as out:
        subprocess.run(rec['run'],cwd=leaf,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
    raw_files=list(raw.glob('*.cif'))
    if len(raw_files)!=1:
        raise RuntimeError(f'{arm} yielded {len(raw_files)} raw files')
    marker.touch()
    return raw_files[0]

def details(row,m):
    # Record each asparagine clearance so the protected site is explicit.
    output={}
    for name,frame in geom.frames.items():
        r,t,_=geom.rigid(geom.ca(frame['A'])[geom.focus_core],geom.ca(m['A'])[geom.focus_core])
        binder=geom.xyz(m['D'])@r+t
        output[name]={str(ui+20):float(geom.cdist([frame['A'][ui]['ND2'].coord],binder).min())
                      for ui in geom.glycans}
    return output

def sequence(row,m,known):
    leaf=work/row['arm']/'inverse'
    leaf.mkdir(exist_ok=True)
    p=leaf/'scaffold.pdb'
    geom.save(m,p)
    args=[str(geom.mpnn_python),'-Bu',str(geom.mpnn),'--pdb_path',str(p),'--pdb_path_chains','D',
         '--out_folder',str(leaf),'--num_seq_per_target','1','--sampling_temp','0.2','--batch_size','1',
         '--use_soluble_model','--model_name','v_48_020','--seed',str(contract['diffusion_seed'])]
    fasta=leaf/'seqs/scaffold.fa'
    if not fasta.is_file():
        with (leaf/'mpnn.log').open('w') as out:
            subprocess.run(args,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4',
                                        OPENBLAS_NUM_THREADS='4'),stdout=out,stderr=subprocess.STDOUT,check=True)
    (leaf/'command.json').write_text(json.dumps(args,indent=2)+'\n')
    lines=fasta.read_text().splitlines()
    assert len(lines)==4
    seq=lines[3].split('/')[-1]
    assert len(seq)==77 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
    score=re.search(r'(?<!global_)score=([0-9.]+)',lines[2])
    assert score
    hashed=hashlib.sha256(seq.encode()).hexdigest()
    reasons=['known_sequence'] if hashed in known else []
    known.add(hashed)
    for res,letter in zip(m['D'],seq):
        res.resname=geom.seq3(letter).upper()
    target=leaf/'designed.cif'
    geom.save(m,target)
    saved=geom.cif.get_structure('saved',target)[0]
    assert geom.aa(saved['D'])==seq and geom.aa(saved['A'])==geom.canonical
    return dict(row,sequence=seq,sequence_sha256=hashed,source=str(target),binder_chain='D',
                target_output_to_canonical={'A':'A'},
                alignment_core_uniprot=contract['alignment_core_uniprot'],
                geometry_pass=not reasons,rejection_reasons=reasons,
                mpnn_score=float(score.group(1)))

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--check-only',action='store_true')
    args=cli.parse_args()
    assert len(cmd)==2 and set(cmd)==set(contract['arms'])
    assert contract['geometry_gate']==json.loads((alt/'alternate-preregister.json').read_text())['geometry_gate']
    assert all((work/a/'input-check/design.cif').stat().st_size>0 for a in cmd)
    assert len(set(x['source_sha256'] for x in cmd.values()))==1
    invariant=(cmd['no_exclusion']['run'][0:5],cmd['exclude_n151_n182_neighborhood']['run'][0:5])
    assert invariant[0]==invariant[1]
    if args.check_only:
        print(json.dumps({'stage':'cpu_ready','arms':list(cmd),'model_steps':['design'],
                          'total_expected_backbones':2,'same_seed':contract['diffusion_seed'],
                          'planned_max_sequences_after_geometry':2}))
        return
    started=time.monotonic()
    put('generation-state.json',{'stage':'generating','arms':list(cmd)})
    try:
        candidates=[]
        accepted=[]
        for arm,rec in cmd.items():
            original=run_arm(arm,rec)
            normalized=work/'normalized'/arm/f"seed_{contract['diffusion_seed']}"/'predictions'/f'{arm}_sample_0.cif'
            normalized.parent.mkdir(parents=True,exist_ok=True)
            if normalized.exists():
                assert normalized.is_symlink() and normalized.resolve()==original.resolve()
            else:
                normalized.symlink_to(original.resolve())
            row,normalized_model=geom.geometry_one(normalized)
            label='il7ra_boltz72_dual_glyco_'+arm
            row.update({'id':label,'arm':arm,'backbone':label,'generator':'BoltzGen paired',
                        'source_backbone':str(original),'raw_seed':contract['diffusion_seed'],
                        'glycan_attachment_sites_A':details(row,normalized_model)})
            candidates.append(row)
            if row['geometry_pass']:
                accepted.append((row,normalized_model))
        put('geometry.json',candidates)
        known={r['sequence_sha256'] for r in csv.DictReader(
            (parent/'registry/candidates.tsv').open(),delimiter='\t')}
        proposals=[sequence(row,model,known) for row,model in accepted]
        put('ledger-proposals.json',proposals)
        selected=[]
        for row in proposals:
            if not row['geometry_pass']:
                continue
            chain=geom.cif.get_structure('input',row['source'])[0]['D']
            coords=geom.ca(chain)
            if any(each['rmsd_A'] is not None and each['rmsd_A']<=2 and each['aligned_fraction']>=.8
                   for each in (geom.similarity(coords,q) for _,q in selected)):
                continue
            selected.append((row,coords))
        put('panel.json',[row for row,_ in selected])
        summary={'stage':'geometry_pass' if selected else 'stopped_at_geometry','raw_backbones':len(candidates),
            'geometry_pass_backbone_families':len(accepted),'generated_sequences':len(proposals),
            'passed_sequence_dedup':sum(x['geometry_pass'] for x in proposals),
            'representatives_sent_for_monomer':len(selected),
            'wall_s':time.monotonic()-started,'paired_arms':[x['arm'] for x in candidates],
            'home_N182_min_distance_A':{x['arm']:x['glycan_attachment_sites_A']['lead62']['182'] for x in candidates}}
        put('stage-counts.json',summary)
        put('generation-state.json',{'stage':'complete',**{k:v for k,v in summary.items() if k!='stage'}})
        print(json.dumps(summary))
    except Exception as e:
        put('generation-state.json',{'stage':'technical_failed','wall_s':time.monotonic()-started,'error':str(e)})
        raise

if __name__=='__main__':
    main()


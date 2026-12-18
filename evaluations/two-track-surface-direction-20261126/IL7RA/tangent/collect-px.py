from pathlib import Path
from collections import defaultdict
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser, PDBIO, MMCIFParser, MMCIFIO
from Bio.SeqUtils import seq1, seq3

work=Path(__file__).resolve().parent
project=work.parents[3]
calibration=project/'evaluations/two-track-calibration-20261125'
sys.path.insert(0,str(calibration/'independent'))
from screen import physical_summary, similarity
preregister=json.loads((work/'alternate-preregister.json').read_text())
audit=json.loads((work/'surface-audit.json').read_text())
gate=preregister['geometry_gate']
pdb=PDBParser(QUIET=True)
cif=MMCIFParser(QUIET=True)
canonical=''.join((calibration/'bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1:])
source_directory=work/'pxdesign-raw'
tool_root=project.parents[2]/'opt/cjcup-toolkit-v14'
mpnn=tool_root/'ProteinMPNN/protein_mpnn_run.py'
mpnn_python=tool_root/'modern-reuse-env/bin/python'
backbone_atoms={'N','CA','C','O'}
focus_core=np.array(preregister['alignment_core_uniprot'])-21
groups=[set(g) for g in preregister['patch']['contact_clusters']]
anchors=set().union(*groups)
old_footprints=[set(x) for x in audit['prior_footprints'].values()]
glycans=[i-20 for i in audit['protected_glyco_uniprot']]
frames={p.stem:pdb.get_structure(p.stem,p)[0] for p in sorted((work/'conformers').glob('*.pdb'))}

def put(name,value):
    p=work/name
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(value,indent=2)+'\n')
    tmp.replace(p)

def aa(chain):
    return ''.join(seq1(r.resname) for r in chain if 'CA' in r)

def ca(chain):
    return np.array([r['CA'].coord for r in chain if 'CA' in r])

def xyz(entity):
    return np.array([a.coord for a in entity.get_atoms() if a.element not in {'H','D'}])

def rigid(ref,moving):
    a,b=ref.mean(0),moving.mean(0)
    u,_,v=np.linalg.svd((moving-b).T@(ref-a))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    t=a-b@rot
    return rot,t,float(np.sqrt(np.sum((moving@rot+t-ref)**2,axis=1).mean()))

def save(model,path):
    io=MMCIFIO() if path.suffix=='.cif' else PDBIO()
    io.set_structure(model)
    io.save(str(path))

def put_binder(model,binder,rotation,translation):
    ligand=binder.copy()
    ligand.detach_parent()
    ligand.id='D'
    for index,r in enumerate(list(ligand),1):
        ligand.detach_child(r.id)
        r.id=(' ',index,' ')
        r.resname='ALA'
        for atom in list(r):
            if atom.name not in backbone_atoms:
                r.detach_child(atom.id)
            else:
                atom.coord=atom.coord@rotation+translation
        assert set(a.name for a in r)==backbone_atoms, index
        ligand.add(r)
    new=model.copy()
    new.add(ligand)
    return new

def contacts(target,binder):
    bind_atoms=[a for a in binder.get_atoms()]
    bind_xyz=np.array([a.coord for a in bind_atoms])
    distances=cdist(xyz(target),bind_xyz)
    lig_cont={}
    for row in target:
        mins=cdist(xyz(row),bind_xyz).min(axis=0)
        atom_hits=np.flatnonzero(mins<=gate['anchor_hit_A_heavy'])
        if len(atom_hits):
            lig_cont[row.id[1]+20]=sorted({bind_atoms[i].parent.id[1] for i in atom_hits})
    return {'footprint':sorted(lig_cont),'anchor_hits':sorted(anchors&set(lig_cont)),
            'anchor_binder_contacts':{i:lig_cont[i] for i in sorted(anchors&set(lig_cont))},
            'min_heavy_A':float(distances.min()),
            'min_glycan_attachment_A':float(cdist([target[i]['ND2'].coord for i in glycans],bind_xyz).min()),
            'min_tail_attachment_A':float(cdist([target[219]['C'].coord],bind_xyz).min())}

def geometry_one(raw):
    frame_id=preregister['source_conditions'][raw.parent.parent.parent.name]
    fixed=frames[frame_id]
    cid=f'il7ra_px75_0_{raw.stem}'
    datum={'id':cid,'source':str(raw),'source_backbone':str(raw),'backbone':cid,
           'generator':'PXDesign plus SolubleMPNN','parent':'il7_long_design_7_1','source_conformer':frame_id}
    model=cif.get_structure(raw.stem,raw)[0]
    target,=[ch for ch in model if aa(ch)==canonical]
    binder,=[ch for ch in model if ch is not target]
    assert len(binder)==77 and len(target)==219
    assert [r.id[1] for r in target]==list(range(1,220))
    rot,trans,target_fit=rigid(ca(fixed['A'])[focus_core],ca(target)[focus_core])
    original=put_binder(fixed,binder,rot,trans)
    consistent=[]
    counts, _=physical_summary([original['A']],original['D'])
    comparisons={}
    for other,frame in frames.items():
        r,t,rms=rigid(ca(frame['A'])[focus_core],ca(original['A'])[focus_core])
        moved=put_binder(frame,original['D'],r,t)
        record=contacts(moved['A'],moved['D'])
        record['domain_core_fit_A']=rms
        comparisons[other]=record
    home=comparisons[frame_id]
    home_hits=set(home['footprint'])
    for frame_id_2,record in comparisons.items():
        matched=set(record['footprint'])
        record['fraction_home_contacts_retained']=len(home_hits&matched)/max(1,len(home_hits))
        sides=[set().union(*(set(record['anchor_binder_contacts'][i]) for i in g if i in record['anchor_binder_contacts']))
               for g in groups]
        record['both_independently_contacted_clusters']=bool(sides[0] and sides[1] and len(sides[0]|sides[1])>=2)
        if (len(record['anchor_hits'])>=gate['min_anchor_hits'] and record['both_independently_contacted_clusters'] and
            record['min_heavy_A']>=gate['min_cross_atom_clearance_A'] and record['min_glycan_attachment_A']>=gate['min_ND2_clearance_A'] and
            record['min_tail_attachment_A']>=gate['min_tail_clearance_A'] and 
            record['fraction_home_contacts_retained']>=gate['min_shared_targets_other_frames']):
            consistent.append(frame_id_2)
    nearest=max(len(home_hits&i)/max(1,len(home_hits|i)) for i in old_footprints)
    rows=list(original['D'])
    gap=max(float(np.linalg.norm(x['C'].coord-y['N'].coord)) for x,y in zip(rows,rows[1:]))
    reason=[]
    if target_fit>3:reason.append('PX_target_core_mismatch')
    if gap>1.8:reason.append('binder_continuity')
    if home['min_heavy_A']<gate['min_cross_atom_clearance_A']:reason.append('cross_chain_steric_overlap')
    if len(home['anchor_hits'])<gate['min_anchor_hits'] or not home['both_independently_contacted_clusters']:
        reason.append('insufficient_distributed_anchor_contacts')
    if counts['target_residues']<gate['min_target_backbone_contact_residues'] or counts['binder_residues']<gate['min_binder_backbone_contact_residues'] or counts['binder_backbone_burial_A2']<gate['min_bind_backbone_burial_A2'] or counts['ca_pairs']<gate['min_Ca_contact_pairs']:
        reason.append('insufficient_backbone_interface')
    if nearest>gate['max_previous_footprint_jaccard']:reason.append('known_footprint')
    if home['min_glycan_attachment_A']<gate['min_ND2_clearance_A']:reason.append('glycan_attachment_proximity')
    if home['min_tail_attachment_A']<gate['min_tail_clearance_A']:reason.append('tail_proximity')
    gly_ref=pdb.get_structure('observed_N151',work/'public/3DI3.pdb')[0]
    shared=[k for k in focus_core if int(k)+1 in gly_ref['B'] and 'CA' in gly_ref['B'][int(k)+1] and int(k)+1 not in (131,132,133,162)]
    rg,tg,_=rigid(ca(original['A'])[shared],np.array([gly_ref['B'][int(k)+1]['CA'].coord for k in shared]))
    for site,chain in ((151,'C'),(65,'D'),(49,'E')):
        sugar=xyz(gly_ref[chain])@rg+tg
        sugars=cdist(xyz(original['D']),sugar)
        datum[f'observed_N{site}_min_A']=float(sugars.min())
        datum[f'observed_N{site}_pairs_under_2A']=int((sugars<2).sum())
        if sugars.min()<gate['min_cross_atom_clearance_A']:
            reason.append(f'observed_N{site}_sugar_overlap')
    where=preregister['placement_validation']
    axis=ca(original['D']).mean(0)-np.asarray(where['anchor_center'])
    cos=float((axis/np.linalg.norm(axis))@np.asarray(where['direction']))
    datum['planned_approach_cosine']=cos
    if cos<where['minimum_cosine']:reason.append('whole_binder_approach_not_recovered')
    if len(consistent)<3:reason.append('surface_not_maintained_across_conformers')
    datum.update({'reference_target_core_rmsd_A':target_fit,'max_peptide_CN_A':gap,
                  'interface_geometry':counts,'geometry_across_frames':comparisons,'robust_frames':consistent,
                  'previous_max_footprint_jaccard':nearest,'rejection_reasons':reason,'geometry_pass':not reason})
    return datum,original

def inverse(row,model,registered):
    inputs=work/'mpnn-inputs'
    inputs.mkdir(exist_ok=True)
    stamped=inputs/(row['id']+'.pdb')
    save(model,stamped)
    leaf=work/'mpnn'/row['id']
    leaf.mkdir(parents=True,exist_ok=True)
    fasta=leaf/'seqs'/(row['id']+'.fa')
    cmd=[str(mpnn_python),'-Bu',str(mpnn),'--pdb_path',str(stamped),'--pdb_path_chains','D',
         '--out_folder',str(leaf),'--num_seq_per_target','4','--sampling_temp','0.2','--batch_size','4',
         '--use_soluble_model','--model_name','v_48_020','--seed','693103']
    if not fasta.is_file():
        with (leaf/'run.log').open('w') as log:
            subprocess.run(cmd,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4',
                                        OPENBLAS_NUM_THREADS='4'),stdout=log,stderr=subprocess.STDOUT,check=True)
    names=(leaf/'command.json')
    names.write_text(json.dumps(cmd,indent=2)+'\n')
    corpus=fasta.read_text().splitlines()
    assert len(corpus)>=4
    seqs=[]
    visited=set()
    for n,(label,line) in enumerate(zip(corpus[2::2],corpus[3::2]),1):
        seq=line.split('/')[-1]
        m=re.search(r'(?<!global_)score=([0-9.]+)',label)
        assert len(seq)==77 and m and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY'), label
        hashed=hashlib.sha256(seq.encode()).hexdigest()
        duplicate=hashed in registered or hashed in visited
        visited.add(hashed)
        out=work/'designs'/f"{row['id']}_{n}.cif"
        out.parent.mkdir(exist_ok=True)
        copy=model.copy()
        for res,letter in zip(copy['D'],seq):
            res.resname=seq3(letter).upper()
        save(copy,out)
        reread=cif.get_structure(out.stem,out)[0]
        assert aa(reread['D'])==seq and aa(reread['A'])==canonical
        seqs.append(dict(row,id=out.stem,sequence=seq,sequence_sha256=hashed,source=str(out),
                        binder_chain='D',target_output_to_canonical={'A':'A'},
                        alignment_core_uniprot=preregister['alignment_core_uniprot'],
                        mpnn_score=float(m.group(1)),geometry_pass=not duplicate,
                        rejection_reasons=['known_sequence'] if duplicate else [],
                        property_flags=(['cysteine'] if 'C' in seq else [])+(['N_linked_sequon'] if re.search('N[^P][ST]',seq) else [])))
    return seqs

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--check-only',action='store_true')
    args=cli.parse_args()
    assert set(frames)=={'lead62','lead63','independent62','independent63'}
    assert all(aa(m['A'])==canonical and set(m.child_dict)=={'A'} for m in frames.values())
    assert mpnn.is_file() and mpnn_python.is_file()
    if args.check_only:
        print(json.dumps({'frames':len(frames),'geometry_groups':list(map(sorted,groups)),'mpnn':str(mpnn)}))
        return
    stage=json.loads((work/'generation-state.json').read_text())
    assert stage['stage']=='complete'
    candidates=list(csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t'))
    known={x['sequence_sha256'] for x in candidates}
    accepted_shapes=[]
    accepted_family_slots=[]
    proposals=[]
    stages=[]
    for raw in sorted(source_directory.rglob('*_sample_*.cif')):
        try:
            row,model=geometry_one(raw)
        except (AssertionError,KeyError,ValueError) as exc:
            stages.append({'source':str(raw),'geometry_pass':False,
                           'rejection_reasons':[f'raw_input_normalization: {exc}']})
            continue
        stages.append(row)
        if row['geometry_pass']:
            sizes=ca(model['D'])
            shape=[similarity(sizes,arr) for arr in accepted_shapes]
            duplicate=any(q['rmsd_A'] is not None and q['rmsd_A']<=2 and q['aligned_fraction']>=.8 for q in shape)
            row['same_family_comparisons']=shape
            if duplicate:
                row['rejection_reasons'].append('backbone_family_duplicate')
                row['geometry_pass']=False
                continue
            accepted_shapes.append(sizes)
            accepted_family_slots.append((row,model))
    put('geometry.json',stages)
    assert stages
    for row,model in accepted_family_slots:
        found=inverse(row,model,known)
        known.update(x['sequence_sha256'] for x in found)
        proposals.extend(found)
    put('ledger-proposals.json',proposals)
    within=defaultdict(list)
    for p in proposals:
        if p['geometry_pass']:
            within[p['backbone']].append(p)
    best=[min(ps,key=lambda q:(q['mpnn_score'],q['id'])) for ps in within.values()]
    best.sort(key=lambda q:(-len(q['robust_frames']),-q['interface_geometry']['binder_backbone_burial_A2'],q['id']))
    selected=best[:1]
    put('panel.json',selected)
    status={'raw_backbones':len(stages),'geometry_pass_backbone_families':len(accepted_family_slots),
        'generated_sequences':len(proposals),'passed_sequence_dedup':sum(s['geometry_pass'] for s in proposals),
        'representatives_sent_for_monomer':len(selected),'stage':'geometry_pass' if selected else 'stopped_at_geometry'}
    put('stage-counts.json',status)
    print(json.dumps(status))

if __name__=='__main__':
    main()


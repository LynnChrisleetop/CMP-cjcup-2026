#!/usr/bin/env python3
import csv
import hashlib
import itertools
import json
import sys
from pathlib import Path

import Bio
import numpy as np
import scipy
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial.distance import cdist

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
E=ROOT/'evaluations'
RFD=E/'tl1a-rfd4-confirmed-face-20261125'
IL=E/'il7ra-independent-pilot-20261125'
TL='tl_prospective_fixed_2'
RF='tl_rfd4_confirmed_face_altpatch_rfd4_0_0'
LEAD='il7_long_design_7_1'
IND='il7_boltz_independent_design_3_0'
BACKBONE={'N','CA','C','O'}
HYDROPHOBIC={'ALA','VAL','ILE','LEU','MET','PHE','TRP','TYR','CYS'}
SASA=ShrakeRupley(probe_radius=1.4,n_points=160)
PARSER=PDBParser(QUIET=True)
MMCIF=MMCIFParser(QUIET=True)
all_inputs=set()

def used(path):
    path=Path(path)
    assert path.is_file(),path
    all_inputs.add(path)
    return path

def residues(chain):
    return [r for r in chain if 'CA' in r and r.id[0]==' ']

def ca(chain):
    return np.array([r['CA'].coord for r in residues(chain)])

def atoms(chain):
    return [a for r in residues(chain) for a in r if a.element not in {'H','D'}]

def filtered(model, keep_backbone=False, binder_only=None, trim=0):
    copy=model.copy()
    for chain in list(copy):
        if binder_only is not None and (chain.id=='D')!=binder_only:
            copy.detach_child(chain.id)
            continue
        retained=residues(chain)
        remove_ids={r.id for r in list(chain) if r not in retained}
        if chain.id!='D':
            remove_ids.update(r.id for r in retained[:trim])
        for rid in remove_ids:
            chain.detach_child(rid)
        for residue in chain:
            for atom in list(residue):
                if atom.element in {'H','D'} or keep_backbone and atom.id not in BACKBONE:
                    residue.detach_child(atom.id)
    return copy

def summary(values):
    values=np.asarray(values)
    if not values.size:
        return dict(n=0,below10=0,minimum=None,median=None,p90=None)
    return dict(n=int(values.size),below10=int((values<10.).sum()),minimum=float(values.min()),
                median=float(np.median(values)),p90=float(np.quantile(values,0.90)))

def atomkey(atom):
    r=atom.parent
    return (r.parent.id,r.id,atom.id)

def sasa(model, keep_backbone=False, trim=0):
    complex_=filtered(model,keep_backbone=keep_backbone,trim=trim)
    SASA.compute(complex_)
    total={atomkey(a):float(a.sasa) for a in complex_.get_atoms()}
    delta={}
    fractions={}
    isolated={}
    for binder_only,role in ((True,'binder'),(False,'target')):
        component=filtered(model,keep_backbone=keep_backbone,binder_only=binder_only,trim=trim)
        SASA.compute(component,level='R')
        delta[role]=float(sum(a.sasa-total[atomkey(a)] for a in component.get_atoms()))
        isolated.update({atomkey(a):float(a.sasa) for a in component.get_atoms()})
        if binder_only:
            chain=component['D']
            contributions={i+1:float(r.sasa) for i,r in enumerate(chain) if r.resname in HYDROPHOBIC}
            exposed=set(i for i,s in contributions.items() if s>=10.0)
            positions=ca(chain)
            distances=cdist(positions,positions)
            patches=[]
            while exposed:
                seed=min(exposed)
                group={seed}
                stack=[seed]
                exposed.remove(seed)
                while stack:
                    current=stack.pop()
                    near={i for i in exposed if distances[current-1,i-1]<=7.0}
                    exposed.difference_update(near)
                    group.update(near)
                    stack.extend(sorted(near))
                patches.append(dict(area_A2=sum(contributions[i] for i in group),residues=sorted(group)))
            fractions=dict(total_A2=float(sum(r.sasa for r in chain)),
                hydrophobic_pct=float(100.*sum(contributions.values())/sum(r.sasa for r in chain)),
                largest_patch=max(patches,key=lambda x:x['area_A2'],default=None))
    return dict(deltaSASA_A2=delta,isolated_binder=fractions),total,isolated

def model_geometry(model, atom_view, trim=0):
    backbone_only=atom_view=='backbone'
    m=filtered(model,keep_backbone=backbone_only,trim=trim)
    area,complex_area,free_area=sasa(model,keep_backbone=backbone_only,trim=trim)
    b=atoms(m['D'])
    bcoord=np.array([a.coord for a in b])
    exposed_by_chain={}
    all_target=[]
    summaries={}
    binder_polar=set()
    target_polar=set()
    for chain in m:
        if chain.id=='D':
            continue
        target=atoms(chain)
        all_target.extend(target)
        distances=cdist(np.array([a.coord for a in target]),bcoord)
        contact=set()
        for i,j in zip(*np.where(distances<=4.5)):
            contact.add((target[i].parent.id[1],b[j].parent.id[1]))
        for i,j in zip(*np.where(distances<=3.5)):
            if target[i].element in {'N','O'} and b[j].element in {'N','O'}:
                target_polar.add(atomkey(target[i]))
                binder_polar.add(atomkey(b[j]))
        summaries[chain.id]=dict(heavy_atom_pairs_lt_1p5=int((distances<1.5).sum()),
            min_heavy_distance_A=float(distances.min()),residue_pairs_le4p5=len(contact),
            target_residues_le4p5=len({p[0] for p in contact}),
            binder_residues_le4p5=len({p[1] for p in contact}),
            CA_pairs_lt8=int((cdist(ca(chain),ca(m['D']))<8).sum()),
            target_deltaSASA_A2=float(sum(free_area[atomkey(a)]-complex_area[atomkey(a)] for a in target)))
        exposed_by_chain[chain.id]=len(target)
    polar={}
    for side,side_atoms,proximate in (('target',all_target,target_polar),('binder',b,binder_polar)):
        buried=[a for a in side_atoms if a.element in {'N','O'}
            and free_area[atomkey(a)]-complex_area[atomkey(a)]>=4 and complex_area[atomkey(a)]<=2]
        polar[side]=dict(interface_buried_NO_atoms=len(buried),
            with_no_opposite_NO_within3p5=sum(atomkey(a) not in proximate for a in buried))
    return dict(atom_view=atom_view,target_prefix_removed=trim,binder_atom_count=len(b),
        target_atom_count=exposed_by_chain,chains=summaries,buried_polar_proximity_proxy=polar,**area)

def read_candidate(folder):
    result=json.loads(used(folder/'result.json').read_text())
    pdb=used(folder/'model.pdb')
    model=PARSER.get_structure('prediction',pdb)[0]
    raw=used(folder/'confidence-native.npz')
    with np.load(raw) as z:
        pae=z['pae_angstrom']
    sizes=[len(residues(c)) for c in model]
    assert np.isfinite(pae).all() and pae.shape==(sum(sizes),)*2
    order={chain.id:(int(lo),int(hi)) for chain,lo,hi in zip(model,np.cumsum([0]+sizes[:-1]),np.cumsum(sizes))}
    matrices={}
    for key,(lo,hi) in order.items():
        if key=='D':
            continue
        a,b=order['D']
        matrices[key]=(pae[lo:hi,a:b],pae[a:b,lo:hi].T)
    return dict(model=model,result=result,matrices=matrices,folder=str(folder.relative_to(ROOT)))

def contacts(record, map_):
    m=record['model']
    return {(map_[c.id],int(i),int(j)) for c in m if c.id!='D'
            for i,j in zip(*np.where(cdist(ca(c),ca(m['D']))<8))}

def pae_at(record, keys, map_):
    inv={v:k for k,v in map_.items()}
    return [(float(record['matrices'][inv[c]][0][i,j]),float(record['matrices'][inv[c]][1][i,j])) for c,i,j in keys]

def kabsch(x,y):
    x0=x-x.mean(axis=0)
    y0=y-y.mean(axis=0)
    u,_,v=np.linalg.svd(x0.T@y0)
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return rot,y.mean(axis=0)-x.mean(axis=0)@rot

def rms(x,y):
    return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))

def pose(ref,mov,mask):
    names=sorted(c.id for c in ref['model'] if c.id!='D')
    a={c.id:ca(c) for c in ref['model']}
    b={c.id:ca(c) for c in mov['model']}
    assert len(a['D'])==len(b['D'])
    x=np.concatenate([b[c][mask] for c in names])
    ref_contacts=contacts(ref,dict(zip(names,names)))
    scores=[]
    for perm in itertools.permutations(names):
        y=np.concatenate([a[c][mask] for c in perm])
        rotation,shift=kabsch(x,y)
        core=rms(x@rotation+shift,y)
        binder=rms(b['D']@rotation+shift,a['D'])
        moved=contacts(mov,dict(zip(names,perm)))
        overlap=len(ref_contacts&moved)/max(1,len(ref_contacts|moved))
        scores.append(dict(map=dict(zip(names,perm)),core_RMSD_A=core,
            whole_target_RMSD_A=rms(np.concatenate([b[c] for c in names])@rotation+shift,
            np.concatenate([a[c] for c in perm])),
            binder_RMSD_A=binder,Jaccard=overlap,target_fit_pass=core<=3.0))
    scores.sort(key=lambda s:(0 if s['target_fit_pass'] else 1,-s['Jaccard'],s['core_RMSD_A'],s['binder_RMSD_A']))
    return scores[0],scores

def paired_contact_pae(ref,mov,mask):
    best,all_maps=pose(ref,mov,mask)
    base={c:c for c in best['map']}
    a,b=contacts(ref,base),contacts(mov,best['map'])
    keys=sorted(a&b)
    before,after=np.asarray(pae_at(ref,keys,base)).reshape(-1,2),np.asarray(pae_at(mov,keys,best['map'])).reshape(-1,2)
    labels=('target_row_binder_col','binder_row_target_col')
    values={direction:dict(ref=summary(before[:,i]),moving=summary(after[:,i]),
            moving_minus_ref=summary(after[:,i]-before[:,i]),
            crossing_up_10=int(np.sum((before[:,i]<10)&(after[:,i]>=10))),
            crossing_down_10=int(np.sum((before[:,i]>=10)&(after[:,i]<10))))
            for i,direction in enumerate(labels)}
    rows=[dict(target_chain=c,target_index1=i+1,binder_index1=j+1,
               ref_t_b=float(v[0]),ref_b_t=float(v[1]),mov_t_b=float(w[0]),mov_b_t=float(w[1]),
               diff_t_b=float(w[0]-v[0]),diff_b_t=float(w[1]-v[1]))
               for (c,i,j),v,w in zip(keys,before,after)]
    return dict(pose=best,all_maps=all_maps,common_contacts=len(keys),reference_contacts=len(a),
                moving_contacts=len(b),union=len(a|b),directions=values),rows

def per_complex(record, include_backbone=False):
    model=record['model']
    geometry=model_geometry(model,'all_heavy')
    if include_backbone:
        geometry['backbone_only']=model_geometry(model,'backbone',trim=16)
    result={}
    for c,(f,r) in record['matrices'].items():
        d=cdist(ca(model[c]),ca(model['D']))
        result[c]={name:dict(all=summary(p),contact=summary(p[d<8]))
            for name,p in [('target_row_binder_col',f),('binder_row_target_col',r)]}
    result_json=record['result']
    return dict(folder=record['folder'],seed=result_json['seed'],
        loops=result_json.get('loops'),steps=result_json.get('sampling_steps'),
        msa_sha256=result_json.get('msa_sha256'),geometry=geometry,directional_PAE=result)

def print_progress(*items):
    print(*items,flush=True)

def main():
    report=dict(methods=dict(heavy_cutoff_A=4.5,ca_cutoff_A_strict=8,
           pae_cutoff_A_strict=10,clash_cutoff_A_strict=1.5,
           probe_radius_A=1.4,sasa_samples=160,
           polar_proxy='Opposite-chain N/O distance only, screens for a buried interface atom without a near N/O. No H-bond geometry or protonation model.',
           patch='Binder in isolation, hydrophobic-residue SASA >=10 A2, C-alpha connectivity <=7 A, includes full atom residue SASA.',
           geometry_scope='Raw and normalized generator coordinates recorded separately from post-alignment and predicted structures. Compare common backbone/target coverage for processing checks.',
           packages=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,biopython=Bio.__version__)))
    print_progress('computing TL1A archive')
    folders={}
    for seed,t in ((56,'two-track-surface-followup-20261125'),(59,'two-track-symmetry-review-20261125')):
        for c in (TL,'tl1a_surface_followup_1'):
            folders[f'{c}:{seed}']=E/t/'TL1A'/'refold'/f'seed{seed}'/c
    for key in (TL,RF):
        folders[key+':46']=RFD/'native-sequon-check'/'ESM'/'seed46'/key
    tl={k:read_candidate(x) for k,x in folders.items()}
    report['TL1A']=dict(archive={k:per_complex(v,k.endswith(':46')) for k,v in tl.items()})
    mask=slice(16,180)
    pairs=[]
    for name,a,b in (
        ('fixed2-across-seeds',f'{TL}:56',f'{TL}:59'),
        ('followup1-across-seeds','tl1a_surface_followup_1:56','tl1a_surface_followup_1:59'),
        ('lead-v-followup-seed56',f'{TL}:56','tl1a_surface_followup_1:56'),
        ('lead-v-followup-seed59',f'{TL}:59','tl1a_surface_followup_1:59')):
        row,contacts_=paired_contact_pae(tl[a],tl[b],mask)
        write_rows('tl1a-'+name+'-contacts.tsv',contacts_)
        pairs.append(dict(comparison=name,reference=a,moving=b,**row))
    report['TL1A']['pairs']=pairs
    stage_files={
        'raw':RFD/'rfd4-design'/'inference_samples'/'tl1a_altpatch80_0'/'tl1a_altpatch80_0_generated.cif',
        'normalized':RFD/'rfd4-normalized'/'altpatch_rfd4_0.cif',
        'intermediate':RFD/'rfd4_arm'/'outputs'/'intermediate_designs_inverse_folded'/'altpatch_rfd4_0_0.cif'}
    design={}
    for phase,path in stage_files.items():
        model=MMCIF.get_structure(phase,used(path))[0]
        trim=0 if phase in ('raw','normalized') else 16
        design[phase]=dict(path=str(path.relative_to(ROOT)),
           full=model_geometry(model,'all_heavy'),matched_backbone=model_geometry(model,'backbone',trim))
    report['TL1A']['RFD4_coordinate_stages']=design
    print_progress('computing IL-7Ralpha archive')
    selected={}
    for seed in (46,60):
        for key in (LEAD,IND):
            selected[f'{key}:{seed}']=read_candidate(IL/f'seed{seed}'/key)
    reference_model=PARSER.get_structure('epitope_ref',used(E/'il7ra-holdout-20261125'/'seed54'/LEAD/'model.pdb'))[0]
    indices=np.where((cdist(ca(reference_model['A']),ca(reference_model['D']))<8).any(axis=1))[0]
    mask=np.array(sorted({j for i in indices for j in range(max(0,i-7),min(len(ca(reference_model['A'])),i+8))}))
    il=dict(epitope_core_indices1=(mask+1).tolist(),archive={k:per_complex(v) for k,v in selected.items()})
    for short,c in (('independent',IND),('lead',LEAD)):
        row,contacts_=paired_contact_pae(selected[f'{c}:46'],selected[f'{c}:60'],mask)
        write_rows('il7ra-'+short+'-contacts.tsv',contacts_)
        il[short+'_paired']=row
    gly=used(IL/'seed60-decision.json')
    il['archived_N182']=json.loads(gly.read_text())['properties']
    report['IL7RA']=il
    manifest=[dict(path=str(x.relative_to(ROOT)),sha256=hashlib.sha256(x.read_bytes()).hexdigest(),
              bytes=x.stat().st_size) for x in sorted(all_inputs)]
    (HERE/'archive-inputs.sha256').write_text(''.join(f"{x['sha256']}  {x['path']}\n" for x in manifest))
    report['source_files']=manifest
    (HERE/'interface-archive-review.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print_progress('completed',len(manifest),'input artifacts')

def write_rows(name,rows):
    if not rows:
        return
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=tuple(rows[0]),delimiter='\t')
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':
    main()

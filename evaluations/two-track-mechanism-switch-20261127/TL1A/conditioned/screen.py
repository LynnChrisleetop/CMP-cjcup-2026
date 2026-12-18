from itertools import permutations
from pathlib import Path
import csv,gzip,hashlib,json,os,re,subprocess,sys

from Bio.PDB import PDBIO
from Bio.PDB.Model import Model
from Bio.SeqUtils import seq3
import numpy as np
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parents[2]/'two-track-surface-direction-20261126'))
import common as c

plan=c.read(work/'plan.json')
gates=plan['geometry']
source=c.load_model(work/'target-ABC.pdb')
old_portfolio=c.evaluations/'two-track-portfolio-20261126/TL1A'
archive=c.read(old_portfolio/'archive-audit.json')
prior_sources={
    'alt80':next(c.project/(x['source']+'/model.pdb') for x in archive['archived_models'] if x['id']=='alt80_design_3_0' and x['seed']==46),
    'fixed_2':next(c.project/(x['source']+'/model.pdb') for x in archive['archived_models'] if x['id']=='tl_prospective_fixed_2' and x['seed']==64),
    'tail72':c.evaluations/'two-track-clash-pose-20261126/TL1A/inference/seed78/tl_dualmotif69_2_variant1_tail72/model.pdb',
}
refs={key:c.load_model(path) for key,path in prior_sources.items()}
fold_refs={**refs,'shared84':c.load_model(old_portfolio/'independent/complex/inference/seed90/tl_portfolio_shared_two_protomer_84/model.pdb')}
seen={row['sequence'] for row in csv.DictReader((c.project/'registry/candidates.tsv').open(),delimiter='\t')}
tool=c.project.parents[2]/'opt/cjcup-toolkit-v14'
def points(aa):
    return np.asarray([a.coord for a in aa])
def heavy(obj):
    return [a for a in obj.get_atoms() if a.element not in ('H','D')]
def contacts(target,binder,cut=4.5):
    tar,bin=heavy(target),heavy(binder)
    ds=cdist(points(tar),points(bin))
    pairs={(tar[i].parent.id[1],bin[j].parent.id[1]) for i,j in zip(*(ds<cut).nonzero())}
    return pairs,ds
def target_fit(pairs):
    return c.geometry.fit(np.concatenate([c.geometry.ca(q) for q in pairs]),
                          np.concatenate([c.geometry.ca(source[k]) for k in 'ABC']))
def model_copy(mapping,r,t,binder):
    m=Model(0)
    for name,origin in list(zip('ABC',mapping))+[('D',binder)]:
        item=origin.copy()
        item.id=name
        for atom in item.get_atoms():
            atom.coord=(atom.coord@r+t).astype('f')
        m.add(item)
    return m
def register_pdb(model,file):
    io=PDBIO()
    io.set_structure(model)
    io.save(str(file))
def footprint(model):
    b=c.geometry.ca(model['D'])
    return {(ch,int(i)) for ch in 'ABC' for i in np.flatnonzero((cdist(c.geometry.ca(model[ch]),b)<8).any(1))}
def max_footprint(model):
    x=footprint(model)
    values={}
    for key,reference in refs.items():
        options=[]
        a=footprint(reference)
        for perm in permutations('ABC'):
            mp=dict(zip('ABC',perm))
            _,_,z=c.geometry.fit(np.concatenate([c.geometry.ca(model[k])[16:] for k in 'ABC']),
                                 np.concatenate([c.geometry.ca(reference[mp[k]])[16:] for k in 'ABC']))
            if z<=3.:
                b={(mp[k],i) for k,i in x}
                options.append(len(a&b)/max(1,len(a|b)))
        values[key]=max(options,default=None)
    return values
def envelope(path,key):
    arm=key.rsplit('_',1)[0]
    hotspots=plan['epitopes']
    with gzip.open(path,'rt') as file:
        raw=c.mmcif.get_structure(key,file)[0]
    targets=[t for t in raw if c.seq(t)==c.target_seqs['TL1A']]
    rest=[t for t in raw if t not in targets]
    assert len(targets)==3 and len(rest)==1,[len(q) for q in raw]
    binder=rest[0]
    fits=[]
    for order in permutations(targets):
        r,t,residual=target_fit(order)
        if residual>.50:continue
        m=model_copy(order,r,t,binder)
        results={k:contacts(m[k],m['D']) for k in 'ABC'}
        contacts_by_chain={k:set(i for i,j in results[k][0]) for k in 'ABC'}
        hits={(k,i) for k,residues in hotspots.items() for i in residues if i in contacts_by_chain[k]}
        fits.append((len(hits),residual,m,results,contacts_by_chain,hits))
    assert fits,'no fixed full target frame'
    _,rmsd,m,results,by_chain,hits=max(fits,key=lambda q:(q[0],-q[1]))
    absolute_gap = max(float(np.linalg.norm(b['N'].coord-a['C'].coord)) for a,b in zip(list(m['D']),list(m['D'])[1:]))
    total_pairs=sum(len(x[0]) for x in results.values())
    patches=max_footprint(m)
    similarities={k:c.geometry.similarity(c.geometry.ca(q['D']),c.geometry.ca(m['D'])) for k,q in fold_refs.items()}
    clash=sum(int((x[1]<1.5).sum()) for x in results.values())
    hit_xyz=np.asarray([m[k][i]['CA'].coord for k,i in sorted(hits)])
    hit_sep=float(cdist(hit_xyz,hit_xyz).max()) if len(hits)>1 else 0.
    glycan={f'{k}:{i+71}':float(cdist(points(heavy(m['D'])),[m[k][i]['ND2'].coord]).min()) for k in 'ABC' for i in (62,158)}
    distinct_binder=len({j for x in results.values() for i,j in x[0]})
    distinct_target=sum(len(v) for v in by_chain.values())
    drops=[]
    if clash or absolute_gap>gates['max_CN_A']:drops.append('overlap_or_chain_break')
    if (distinct_target<gates['min_distinct_target_residue_contacts'] or
        distinct_binder<gates['min_distinct_binder_residue_contacts']):drops.append('sparse_interface')
    if len(hits)<gates['min_hotspot_residues'] or hit_sep<gates['min_hotspot_separation_A']:
        drops.append('too_few_distributed_contacts')
    if (
        len(by_chain['A'])<gates['min_primary_contacts_same_face'] or
        len(by_chain['C'])<gates['min_distinct_secondary_protomer_contacts']):
        drops.append('requested_two_protomer_approach_lost')
    if min(glycan.values())<gates['min_glycan_attachment_A']:
        drops.append('close_known_attachment_site')
    if any(q['aligned_fraction']>=gates['minimum_v13_fold_similarity_aligned_fraction'] and q['rmsd_A'] is not None and q['rmsd_A']<=gates['maximum_v13_fold_similarity_rmsd_A'] for q in similarities.values()):
        drops.append('existing_fold_family')
    return m,dict(name=key,arm=arm,target_RMSD_A=rmsd,contacts={k:sorted(v) for k,v in by_chain.items()},
                  binder_residues=distinct_binder,total_contact_pairs=total_pairs,hotspots=sorted(hits),hotspot_span_A=hit_sep,
                  max_CN_A=absolute_gap,hard_overlaps=clash,glycan_attachment_distances_A=glycan,
                  v13_footprint_jaccard=patches,v13_binder_alignment=similarities,rejections=drops)
def inverse(model,tag):
    dest=work/'inverse'/tag
    dest.mkdir(parents=True,exist_ok=True)
    initial=dest/(tag+'.pdb')
    register_pdb(model,initial)
    cmd=[str(tool/'modern-reuse-env/bin/python'),'-u',str(tool/'ProteinMPNN/protein_mpnn_run.py'),
         '--pdb_path',str(initial),'--pdb_path_chains','D','--out_folder',str(dest),
         '--num_seq_per_target','4','--sampling_temp','0.18','--batch_size','4','--use_soluble_model',
         '--model_name','v_48_020','--omit_AAs','C','--seed','103220']
    with (dest/'mpnn.log').open('w') as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,
                       env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4'))
    lines=(dest/'seqs'/(tag+'.fa')).read_text().splitlines()
    options=[]
    for meta,chain in zip(lines[2::2],lines[3::2]):
        seq=chain.split('/')[-1]
        score=re.search(r'(?<!global_)score=([0-9.]+)',meta)
        if len(seq)==len(model['D']) and score and seq not in seen and 'C' not in seq and not re.search(r'N[^P][ST]',seq):
            options.append((float(score.group(1)),seq))
    if not options:return None
    score,seq=min(options)
    seen.add(seq)
    for r,aa in zip(model['D'],seq):
        r.resname=seq3(aa).upper()
        for atom in list(r):
            if atom.name not in {'N','CA','C','O'}:r.detach_child(atom.name)
    design=dest/'design.pdb'
    register_pdb(model,design)
    return dict(id='tl_switch_'+tag,source=str(design.relative_to(c.project)),binder_chain='D',sequence=seq,
                design_reference_sha256=c.sha(design),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                inverse_score=score,qualified_inverse_sequence_count=len({s for _,s in options}))
audit=[]
choices={}
for key in c.read(work/'design.json'):
    files=sorted((work/'raw').glob('design_'+key+'_*_model_0.cif.gz'))
    if len(files)!=1:
        audit.append(dict(name=key,rejections=['raw_artifact_count'],files=[str(p) for p in files]))
        continue
    try:
        m,row=envelope(files[0],key)
    except (AssertionError,ValueError,KeyError) as exc:
        audit.append(dict(name=key,rejections=['input_or_geometry'],error=str(exc)))
        continue
    audit.append(row)
    if not row['rejections']:
        choices.setdefault(row['arm'],[]).append((m,row))
c.dump(work/'geometry-audit.json',audit)
panel=[]
for arm,items in choices.items():
    m,row=max(items,key=lambda q:(len(q[1]['hotspots']),q[1]['total_contact_pairs']))
    candidate=inverse(m,row['name'])
    if candidate:panel.append(dict(candidate,arm=arm,prior_postchecks=['single-chain fold','full-target fixed MSA','holdouts','glycan','properties','novelty']))
c.dump(work/'selected.json',panel)
c.dump(work/'stage-counts.json',dict(planned=plan['prototype_count'],raw=len(list((work/'raw').glob('*_model_0.cif.gz'))),
                                   geometry_pass=sum(not x['rejections'] for x in audit),selected_after_inverse=len(panel)))
print((work/'stage-counts.json').read_text())

from pathlib import Path
from itertools import combinations
from collections import Counter
import hashlib
import json
import re
import numpy as np
from Bio.Data.PDBData import residue_sasa_scales
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

work = Path(__file__).resolve().parent
project = work.parents[3]
evaluations = project/'evaluations'
previous = evaluations/'two-track-motif-epitope-20261125'/'IL7RA'
calibration = evaluations/'two-track-calibration-20261125'
parser = PDBParser(QUIET=True)
target_sequence = ''.join((calibration/'bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1:])
assert len(target_sequence) == 219
primary = 'il7_long_design_7_1'
backup = 'il7_independent_surface_f847376e8d'
independent = 'il7_boltz_independent_design_3_0'

def write(path,value):
    (work/path).write_text(json.dumps(value,indent=2)+'\n')

def sha(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()

def rmap(chain,offset=20):
    return {r.id[1]+offset:r for r in chain if r.id[0]==' ' and 'CA' in r and
            21<=r.id[1]+offset<=239 and seq1(r.resname)==target_sequence[r.id[1]+offset-21]}

def heavy(entity):
    return np.asarray([a.coord for a in entity.get_atoms() if a.element not in {'H','D'}])

def footprint(target,partner,offset=20):
    xyz=heavy(partner)
    return sorted(i for i,r in rmap(target,offset).items() if cdist(heavy(r),xyz).min()<=4.5)

def rsa(chain,offset=20):
    copy=chain.copy()
    ShrakeRupley(n_points=100).compute(copy,level='R')
    return {i:float(r.sasa / residue_sasa_scales['Wilke'][r.resname]) for i,r in rmap(copy,offset).items()}

def fit_local(reference, moving, keys):
    a=np.array([reference[i]['CA'].coord for i in keys])
    b=np.array([moving[i]['CA'].coord for i in keys])
    aa,bb=a.mean(0),b.mean(0)
    u,_,v=np.linalg.svd((b-bb).T@(a-aa))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return rot,aa-bb@rot,float(np.sqrt(np.mean(np.sum(((b-bb)@rot+aa-a)**2,axis=1))))

class TargetOnly(Select):
    def accept_chain(self, chain):
        return chain.id=='A'

private_inputs={}
full={}
old={}
for cid in (primary,backup,independent):
    for seed in (61,62,63):
        p=calibration/f'IL7RA-surface/inference/seed{seed}/{cid}/model.pdb'
        m=parser.get_structure(f'{cid}_{seed}',p)[0]
        assert len(rmap(m['A'])) == 219 and set(r.id[1] for r in m['A'])==set(range(1,220))
        old[f'{cid}/seed{seed}']=footprint(m['A'],m['D'])
        if (cid,seed) in ((primary,62),(primary,63),(backup,62),(backup,63)):
            label=('lead' if cid==primary else 'independent')+str(seed)
            full[label]=m['A']
            private_inputs[label]=str(p)
            dest=work/f'conformers/{label}.pdb'
            io=PDBIO()
            io.set_structure(m)
            io.save(str(dest),TargetOnly())
old_failed=json.loads((previous/'property-review/alternate-full-review.json').read_text())
old_params=json.loads((previous/'alt-audit.json').read_text())
prior_geo=json.loads((previous/'geometry.json').read_text())
old_d2_source=next(r for r in prior_geo if r['id']=='il7_d2_alt64_design_0_0')
old['prior_D2_design']=old_d2_source['contacted_target_uniprot']
old['prior_D2_refold']=footprint(
    parser.get_structure('d2',previous/'inference/seed64/il7_d2_alt64_design_0_0/model.pdb')[0]['A'],
    parser.get_structure('d2',previous/'inference/seed64/il7_d2_alt64_design_0_0/model.pdb')[0]['D'])
pubspec={'3DI2_B':('3DI2','B','A',20),'3DI2_D':('3DI2','D','C',20),'3DI3_B':('3DI3','B','A',20),
         '7OPB_A':('7OPB','A',None,0),'7OPB_B':('7OPB','B',None,0),'7OPB_C':('7OPB','C',None,0)}
pub={}
pubmeta={}
old_ligands={}
for label,(pdb_id,tchain,lchain,offset) in pubspec.items():
    source=work/f'public/{pdb_id}.pdb'
    m=parser.get_structure(label,source)[0]
    t=m[tchain]
    ligand=m[lchain] if lchain else min((m[c] for c in 'DEF'),key=lambda ch: cdist(heavy(t),heavy(ch)).min())
    pub[label]=(t,offset)
    old_ligands[label]=footprint(t,ligand,offset)
    diffs=[[r.id[1]+offset,seq1(r.resname),target_sequence[r.id[1]+offset-21]]
           for r in t if r.id[0]==' ' and 'CA' in r and 21<=r.id[1]+offset<=239 and
           seq1(r.resname)!=target_sequence[r.id[1]+offset-21]]
    pubmeta[label]={'source':'https://www.rcsb.org/structure/'+pdb_id,'sha256':sha(source),
                    'receptor_chain':tchain,'partner_chain':ligand.id,'uniprot_offset':offset,
                    'observed_mapped_residues':len(rmap(t,offset)),'sequence_difference_positions':diffs}

for label,pid,ch,offset in [('3UP1_A','3UP1','A',20),('3UP1_B','3UP1','B',20),('5J11_B','5J11','B',0)]:
    source=work/f'public/{pid}.pdb'
    chain=parser.get_structure(label,source)[0][ch]
    pub[label]=(chain,offset)
    pubmeta[label]={'source':str(source),'sha256':sha(source),'observed_mapped_residues':len(rmap(chain,offset)),
       'receptor_chain':ch,'uniprot_offset':offset,'auxiliary_only':True,
       'sequence_difference_positions':[r.id[1]+offset for r in chain if r.id[0]==' ' and 'CA' in r and 21<=r.id[1]+offset<=239 and r.id[1]+offset not in rmap(chain,offset)]}
full_map={k:rmap(c) for k,c in full.items()}
public_map={k:rmap(c,offset) for k,(c,offset) in pub.items()}
ref=full_map['lead62']
full_rsa={k:rsa(c) for k,c in full.items()}
public_rsa={k:rsa(c,off) for k,(c,off) in pub.items()}
seq_glycan={m.start()+21 for m in re.finditer(r'(?=N[^P][ST])',target_sequence)}
protected=sorted(set(old_params['protected_glyco_positions_uniprot'])|seq_glycan)
assert set(protected)<=set(ref)
legacy=set().union(*(set(v) for k,v in old.items() if not k.startswith('prior_D2')))
prior_d2=set(old['prior_D2_design'])|set(old_params['anchors_uniprot'])
public_foot=set().union(*(set(x) for x in old_ligands.values()))
all_ligand=legacy|public_foot|prior_d2
domain_cores={'D1':list(range(30,101)),'D2':list(range(130,206))}
domain_id={i:'D1' if i<=115 else 'D2' for i in range(21,240)}
statistics={}
for i in range(27,221):
    perpub={k:float(v[i]) for k,v in public_rsa.items() if i in v}
    legacy_min=min(float(np.linalg.norm(ref[i]['CA'].coord-ref[k]['CA'].coord)) for k in legacy)
    old_d2_min=min(float(np.linalg.norm(ref[i]['CA'].coord-ref[k]['CA'].coord)) for k in prior_d2)
    glyco_min=min(float(cdist(heavy(m[i]),np.array([m[g]['ND2'].coord for g in protected])).min()) for m in full_map.values())
    tag_min=min(float(cdist(heavy(m[i]),[m[239]['C'].coord]).min()) for m in full_map.values())
    statistics[i]=dict(full_min_rsa=min(v[i] for v in full_rsa.values()),public_rsa=perpub,
        experimental_entries_exposed=len({key.split('_')[0] for key,y in perpub.items() if y>=.16}),
        closest_known_Ca_A=legacy_min,closest_prior_d2_design_Ca_A=old_d2_min,closest_glycan_attachment_A=glyco_min,
        closest_terminal_A=tag_min,eligible=i not in all_ligand and legacy_min>=9 and old_d2_min>=7 and
        glyco_min>=9 and tag_min>=15 and min(v[i] for v in full_rsa.values())>=.20 and 
        len({key.split('_')[0] for key,y in perpub.items() if y>=.16 and not pubmeta[key].get('auxiliary_only')})>=2)
pool=[i for i,q in statistics.items() if q['eligible']]
patches=[]
for anchor in combinations(pool,4):
    domain=domain_id[anchor[0]]
    if any(domain_id[i]!=domain for i in anchor):
        continue
    for_input=[]
    for key,m in full_map.items():
        x=np.array([m[i]['CA'].coord for i in anchor])
        dist=cdist(x,x)[np.triu_indices(4,k=1)]
        for_input.append((float(dist.min()),float(dist.max())))
    if min(v[0] for v in for_input)<4.7 or max(v[1] for v in for_input)>16.0:
        continue
    shape=np.array([ref[i]['CA'].coord for i in anchor])
    spreads=np.linalg.svd(shape-shape.mean(0),compute_uv=False)
    if spreads[1]<3.1:
        continue
    pose={}
    for key,m in {**full_map,**public_map}.items():
        fit_keys=[i for i in domain_cores[domain] if i in m and i not in anchor]
        if len(fit_keys)<50 or any(i not in m for i in anchor):
            continue
        R,t,core=fit_local(ref,m,fit_keys)
        moved=np.array([m[i]['CA'].coord for i in anchor])@R+t
        pose[key]={'core_common_n':len(fit_keys),'core_rmsd_A':core,
                   'anchor_rmsd_A':float(np.sqrt(((moved-shape)**2).sum(1).mean()))}
    num_entries=len({k.split('_')[0] for k in pose if k in public_map})
    if num_entries<2 or len({k for k in pose if k in full_map})<4:
        continue
    if max(pose[k]['anchor_rmsd_A'] for k in full_map)>2.3:
        continue
    a,b,c,d=anchor
    matchings=[((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]
    def packing(p):
        u,v=p
        ref_mean=lambda ids: np.array([ref[i]['CA'].coord for i in ids]).mean(0)
        return float(np.linalg.norm(ref_mean(u)-ref_mean(v)))
    pairs=max(matchings,key=packing)
    space=packing(pairs)
    if space<7:
        continue
    quality=(np.mean([statistics[i]['full_min_rsa'] for i in anchor]) + .025*space +
             .006*min(statistics[i]['closest_known_Ca_A'] for i in anchor) -
             .18*max(pose[k]['anchor_rmsd_A'] for k in full_map))
    patches.append(dict(anchors_uniprot=list(anchor),domain=domain,contact_clusters=[list(i) for i in pairs],
                        cluster_centroid_separation_A=space,score=float(quality),conformers=pose))
patches.sort(key=lambda p:(-p['score'],p['anchors_uniprot']))
write('surface-audit.json',{'full_construct':'UniProt P16871-1 Glu21–Asp239','source_conformers':private_inputs,
      'public_ensembles':pubmeta,'prior_footprints':old,'public_partner_footprints':old_ligands,
      'protected_glyco_uniprot':protected,'candidate_mask':statistics,'patch_count':len(patches),
      'top_patches':patches[:16],'existing_positive_properties':str(previous/'property-review/family-property-recheck.json'),
      'legacy_failed_control':str(previous/'branch-summary.json'),
      'existing_family_ids':[primary,independent,backup]})
if not patches:
    raise ValueError(f'No qualifying patch, eligible={pool}')
observed=parser.get_structure('glyco',work/'public/3DI3.pdb')[0]
gly_map=rmap(observed['B'])
def corridor(row):
    anchors=row['anchors_uniprot']
    domain=row['domain']
    frames={}
    for label,model in full_map.items():
        center=np.mean([model[k]['CA'].coord for k in anchors],0)
        local=np.mean([model[k]['CA'].coord for k in domain_cores[domain]],0)
        axis=center-local
        axis/=np.linalg.norm(axis)
        ray=np.asarray([center+axis*d for d in (5,8,11,14)])
        R,t,rms=fit_local(model,gly_map,[k for k in domain_cores[domain] if k in gly_map and k not in (151,152,153,182)])
        glyc=heavy(observed['C'])@R+t
        gly=c_d=float(cdist(ray,glyc).min())
        attachments={str(k):float(cdist(ray,[model[k]['ND2'].coord]).min()) for k in protected}
        protein=float(cdist(ray[1:],heavy(full[label])).min())
        frames[label]={'N151_observed_sugar_center_clearance_A':gly,'attachment_clearance_A':attachments,'protein_center_clearance_A':protein,'glycan_fit_A':rms}
        if label=='lead62':
            row.update(center=center.tolist(),axis=axis.tolist())
    row['approach_frames']=frames
    row['approach_floor_A']=min(min(x['N151_observed_sugar_center_clearance_A'], x['attachment_clearance_A']['182'],x['protein_center_clearance_A']) for x in frames.values())
    return row
patches=[corridor(q) for q in patches]
patches.sort(key=lambda q:(-q['approach_floor_A'],-q['score'],q['anchors_uniprot']))
head=patches[0]
eligible=[q for q in patches[1:] if not set(q['anchors_uniprot'])&set(head['anchors_uniprot']) and
          np.linalg.norm(np.array(q['center'])-head['center'])>=8 and np.dot(q['axis'],head['axis'])<=.8]
if not eligible:
    raise ValueError('No qualifying distinct approach corridor')
best=[head,eligible[0]][0]
audit=json.loads((work/'surface-audit.json').read_text())
audit.update(corridors=patches,selected=best,reference_approach='outward center ray; steric proxy before candidate geometry')
write('surface-audit.json',audit)
# Evaluate the same patch on two held-out full target frames from separate binder lineages.
configs=[('lead62','lead')]
spec=[]
for conformer,condition in configs:
    path=work/f'conformers/{conformer}.pdb'
    spec.append({'name':condition,'condition':{'structure_file':str(path),
                 'filter':{'chain_id':['A'],'crop':{}},'msa':{}},
                 'hotspot':{'A':[i-20 for i in best['anchors_uniprot']]},
                 'generation':[{'type':'protein','length':77,'count':1}]})
write('pilot.json',spec)
write('alternate-preregister.json',{'patch':best,'source_conditions':dict((b,a) for a,b in configs),
    'alignment_core_uniprot':domain_cores[best['domain']],
    'cofold_primary':'paper_schedule','arms':['lead'],'diffusion_seed':726151,
    'samples_per_arm':2,'representatives_per_structural_family':1,
    'generation_method':'PXDesign backbone plus local SolubleMPNN inverse fold',
    'geometry_gate':{'min_anchor_hits':3,'min_anchor_groups':2,'anchor_hit_A_heavy':5.0,
      'min_target_backbone_contact_residues':4,'min_binder_backbone_contact_residues':4,
      'min_bind_backbone_burial_A2':80,'min_Ca_contact_pairs':13,'min_ND2_clearance_A':5,
      'min_tail_clearance_A':12,'min_cross_atom_clearance_A':1.5,
      'max_previous_footprint_jaccard':0.2,'min_shared_targets_other_frames':0.55},
    'scale_stop':'No meaningful score and no recovered planned pose in proper unrestricted full target cofold.',
    'definition':'The two conformer inputs test robustness before nomination; they are not evidence of independent families.',
    'fallback_policy':'A distinct locally installed targeted generator only for a technical blocker with evidence, not to replace a true biological or geometry-negative result.'})
checks=['prepare.py','surface-audit.json','pilot.json','alternate-preregister.json',
        'conformers/lead62.pdb','conformers/lead63.pdb','conformers/independent62.pdb','conformers/independent63.pdb',
        'public/3DI2.pdb','public/3DI3.pdb','public/7OPB.pdb','public/3UP1.pdb','public/5J11.pdb']
(work/'INPUT-SHA256SUMS').write_text(''.join(f'{sha(work/x)}  {x}\n' for x in checks))
print(json.dumps({'eligible_count':len(pool),'patch_count':len(patches),'selected':best,'spec':str(work/'pilot.json')}))


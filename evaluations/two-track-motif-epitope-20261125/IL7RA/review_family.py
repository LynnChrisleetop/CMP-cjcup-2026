from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import csv
import json
import re
import sys

import numpy as np
from scipy.spatial.distance import cdist
from Bio.SeqUtils.ProtParam import ProteinAnalysis

work = Path(__file__).resolve().parent
project = work.parents[2]
prior = project/'evaluations/two-track-calibration-20261125/IL7RA-surface'
sys.path.insert(0,str(prior))
import review
from prepare import surface, aa, exposure_metrics, xyz

FOCUS='il7_independent_surface_f847376e8d'
PARENT='il7_boltz_independent_design_3_0'
LEAD='il7_long_design_7_1'
SEEDS=[61,62,63]
KEYS=[FOCUS,PARENT,LEAD]
audit=json.loads((work/'alt-audit.json').read_text())
out=work/'property-review'
out.mkdir(exist_ok=True)

ION_ATOMS={'D':('OD1','OD2'),'E':('OE1','OE2'),'K':('NZ',),'R':('NH1','NH2')}
ION_SIGN={'D':-1,'E':-1,'K':1,'R':1}

def atom_centre(res, symbols):
    atoms=[res[a].coord for a in symbols if a in res]
    assert len(atoms)==len(symbols), (res.id,symbols)
    return np.mean(atoms,axis=0)

def charge_stats(binder, seq, relative):
    info=[]
    for i,r in enumerate(binder,1):
        one=seq[i-1]
        if one in ION_ATOMS and relative[i]>=.25:
            info.append((i,ION_SIGN[one],atom_centre(r,ION_ATOMS[one])))
    max_patches={}
    for sign,label in [(-1,'negative'),(1,'positive')]:
        items=[e for e in info if e[1]==sign]
        if not items:
            max_patches[label]=dict(site=0,neighbors=[],total_ions=0)
            continue
        d=cdist(np.array([x[2] for x in items]),np.array([e[2] for e in info]))
        best=None
        for idx,(site,_,_) in enumerate(items):
            same=[j for j,e in enumerate(info) if d[idx,j]<=8 and e[1]==sign]
            opp=[j for j,e in enumerate(info) if d[idx,j]<=8 and e[1]!=sign]
            row=dict(site=site,neighbors=[info[j][0] for j in same],
                     opposite_ion_positions=[info[j][0] for j in opp],
                     local_same_minus_opposite=len(same)-len(opp),
                     total_ions=len(items))
            if best is None or (len(row['neighbors']), row['local_same_minus_opposite'], -site) > (
                 len(best['neighbors']),best['local_same_minus_opposite'],-best['site']):
                best=row
        max_patches[label]=best
    analysis=ProteinAnalysis(seq)
    return dict(charge_at_pH_7_4=analysis.charge_at_pH(7.4), charge_at_pH_6_5=analysis.charge_at_pH(6.5),
                pI=analysis.isoelectric_point(),exposed_ion_clusters=max_patches,
                histidine_in_pH_charge_only=True)

def patch_rows(seq,exposed,relative,centres):
    metrics=exposure_metrics(seq,exposed,relative,centres)
    # Strongly hydrophobic contiguous sequence runs flagged only as a separate heuristic.
    runs=[dict(start=m.start()+1,end=m.end(),length=len(m.group()))
          for m in re.finditer(r'[AVILMFWYC]{3,}',seq)]
    return dict(metrics, contiguous_hydrophobic_runs=runs,
                metrics_role='exposure and colloidal self-association proxies')

def verify_one(pair):
    seed,cid=pair
    src=prior/'inference'/f'seed{seed}'/cid
    structural, score, protocol=review.read_result(src,expected,cid)
    model,binder,exposed,rsa,centres=surface(src/'model.pdb')
    seq=aa(binder)
    assert seq==expected[cid]
    target=model['A']; heavy_binder=xyz(model['D'].get_atoms())
    clear={}
    for n in audit['protected_glyco_positions_uniprot']:
        asn=target[n-20]
        assert asn.resname=='ASN'
        clear[n]=float(cdist([asn['ND2'].coord],heavy_binder).min())
    terminal=float(cdist([target[219]['C'].coord],heavy_binder).min())
    closest_tail=float(cdist(np.vstack([xyz(target[i].get_atoms()) for i in range(211,220)]),
                             heavy_binder).min())
    available=prior/'reviews'/f'seed{seed}'/cid/f'N182-seed{seed}'/'glycan'/'summary.json'
    if available.exists():
        glycan=json.loads(available.read_text())[0]
        glycan['report_source']=str(available)
    else:
        glycan=review.graft(src/'model.pdb',seed,out/f'seed{seed}'/cid/'N182')
        glycan['report_source']=str(out/f'seed{seed}'/cid/'N182/glycan/summary.json')
    assert glycan['seed']==seed
    # Preserve the original contact set in UniProt residue indices.
    p=cdist(np.array([r['CA'].coord for r in target]),np.array([r['CA'].coord for r in binder]))
    sites=[int(i)+21 for i in np.flatnonzero((p<8).any(axis=1))]
    return dict(id=cid, seed=seed, seq_sha256=sha256(seq.encode()).hexdigest(),
                score=score, protocol=dict(protocol), residue_contact_CA8_uniprot=sites,
                hydrophobic=patch_rows(seq,exposed,rsa,centres), charge=charge_stats(binder,seq,rsa),
                glycan_attachment_clearance_A=clear,N182_geometrical_ensemble=glycan,
                tail_C_attachment_to_binder_A=terminal,last_nine_residue_heavy_to_binder_A=closest_tail)

expected=json.loads((prior/'inference/inputs/sequences.json').read_text())
with ProcessPoolExecutor(max_workers=3) as pool:
    rows=list(pool.map(verify_one,[(s,cid) for s in SEEDS for cid in KEYS]))
table={(r['seed'],r['id']):r for r in rows}
assert all(table[s,FOCUS]['protocol']==table[s,PARENT]['protocol']==table[s,LEAD]['protocol']
           for s in SEEDS)
comparisons=[]
mask,source=review.stable_core()
for seed in SEEDS:
    t,p,h=[table[seed,cid] for cid in KEYS]
    m=review.parser.get_structure('variant',t['score']['path'])[0]
    par=review.parser.get_structure('parent',p['score']['path'])[0]
    c=review.compare(par,m,mask)
    comparisons.append(dict(seed=seed,delta_ipsae=t['score']['ipsae_min']-p['score']['ipsae_min'],
        hydrophobic_delta_pp=t['hydrophobic']['hydrophobic_SASA_pct']-p['hydrophobic']['hydrophobic_SASA_pct'],
        largest_hydrophobic_patch_delta_A2=t['hydrophobic']['largest_patch_A2']-p['hydrophobic']['largest_patch_A2'],
        charge_delta_pH_7_4=t['charge']['charge_at_pH_7_4']-p['charge']['charge_at_pH_7_4'],
        paired_pose=c))
def verdict():
    holdout=[x for x in comparisons if x['seed'] in (62,63)]
    compatible=all(table[x['seed'],FOCUS]['N182_geometrical_ensemble']['target_and_binder_compatible']>0
                   for x in holdout)
    follows=all(x['delta_ipsae']>=-.02 and x['hydrophobic_delta_pp']<0
                and x['largest_hydrophobic_patch_delta_A2']<0
                and x['paired_pose']['binder_RMSD_A']<=3
                and x['paired_pose']['contact_Jaccard']>=.6
                for x in holdout)
    cluster_gain=[len(table[s,FOCUS]['charge']['exposed_ion_clusters']['negative']['neighbors'])
                  -len(table[s,PARENT]['charge']['exposed_ion_clusters']['negative']['neighbors']) for s in (62,63)]
    return dict(supports_existing_developability_candidate=follows and compatible,
                ownership='existing local draft candidate', negative_patch_neighbour_count_change=cluster_gain,
                follow_up_on_nominal_charge_concentration=all(x>=2 for x in cluster_gain))
report=dict(
    holdout_seeds=[62,63],matched_id_list=KEYS,
    aligned_target_core_source=str(source),target_core_one_based=[int(i)+1 for i in mask],
    measures=rows,comparisons_vs_independent_parent=comparisons,assessment=verdict(),
    note='Computed structure and sequence proxies. N182 library samples mapped di-GlcNAc donors; other sequons and the His attachment use heavy-atom clearances. Exact glycoform, tag/linker conformation, and oligomeric state require experiment.')
(out/'family-property-recheck.json').write_text(json.dumps(report,indent=2)+'\n')
fields=['id','seed','ipsae_min','hydrophobic_SASA_pct','largest_patch_A2','charge_pH_7_4','largest_negative_patch_ions','N182_target_and_binder_compatible','tail_attachment_A','N182_attachment_A']
with (out/'family-property-recheck.tsv').open('w',newline='') as handle:
    writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t')
    writer.writeheader()
    for r in rows:
        writer.writerow(dict(id=r['id'],seed=r['seed'],ipsae_min=f"{r['score']['ipsae_min']:.4f}",
            hydrophobic_SASA_pct=f"{r['hydrophobic']['hydrophobic_SASA_pct']:.3f}",
            largest_patch_A2=f"{r['hydrophobic']['largest_patch_A2']:.1f}",
            charge_pH_7_4=f"{r['charge']['charge_at_pH_7_4']:.2f}",
            largest_negative_patch_ions=len(r['charge']['exposed_ion_clusters']['negative']['neighbors']),
            N182_target_and_binder_compatible=r['N182_geometrical_ensemble']['target_and_binder_compatible'],
            tail_attachment_A=f"{r['tail_C_attachment_to_binder_A']:.2f}",
            N182_attachment_A=f"{r['glycan_attachment_clearance_A'][182]:.2f}"))
print(json.dumps(report['assessment']))

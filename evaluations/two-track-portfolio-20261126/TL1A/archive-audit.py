from __future__ import annotations
from collections import Counter
from pathlib import Path
import csv
import json
import sys
import numpy as np

work=Path(__file__).resolve().parent
ev=work.parents[1]
sys.path.insert(0,str(ev/'two-track-surface-direction-20261126'))
import common as c

targets=['tl_i79t_contact_53A','tl_prospective_fixed_2','tl_solmpnn_a11e_a14r','tl_g53a_r31q',
         'tl_g53a_l33q','tl_g53a_a53s','tl_contact_retained_t28_k31','tl_contact_retained_R60K_E33D',
         'alt80_design_3_0','alt80_R60K','alt80_L78N']
properties=c.previous/'diagnostics/archive-diagnostics.py'
scope={'__file__':str(properties)}
exec(compile(properties.read_text().split('\nif __name__',1)[0],str(properties),'exec'),scope)
def compute(path,x):
    digest=path/'confidence-native.npz'
    structure=path/'model.pdb'
    if not (digest.is_file() and structure.is_file()):return None
    m=c.load_model(structure)
    coords={chain.id:c.geometry.ca(chain) for chain in m}
    assert all(c.seq(m[chain])==c.target_seqs['TL1A'] for chain in 'ABC')
    assert c.seq(m['D'])==x['sequence']
    a=np.load(digest)['pae_angstrom']
    assert a.shape==(sum(map(len,coords.values())),)*2 and np.isfinite(a).all()
    s=c.score_pae(a,'TL1A',[(k,len(v)) for k,v in coords.items()])
    result=c.read(path/'result.json')
    props=scope['sasa'](m)[0]['isolated_binder']
    patch=props['largest_patch']
    _,_,clash=c.scorer.context['read'](structure)
    return dict(scores=s,source=str(path.relative_to(c.project)),model_sha256=c.sha(structure),
                confidence_sha256=c.sha(digest),msa_sha256=result.get('msa_sha256'),properties=dict(
                   pct=props['hydrophobic_pct'],patch_A2=patch['area_A2'] if patch else 0.,hard_overlaps=clash)),coords

rows=list(csv.DictReader((c.project/'registry/candidates.tsv').open(),delimiter='\t'))
reg={x['candidate_id']:x for x in rows if 'tl1a' in x['target_id'].lower()}
entries={}
coords={}
for rec in csv.DictReader((c.project/'registry/evaluations.tsv').open(),delimiter='\t'):
    k=rec['candidate_id']; seed=rec['seed']
    if k not in targets or (k,seed) in entries or seed not in ('46','47','51','52','64'):
        continue
    source=c.project/rec['summary_path']
    if not source.is_file() or source.name!='result.json':continue
    out=compute(source.parent,reg[k])
    if out:
        entries[(k,seed)],coords[(k,seed)]=out
for (k,seed),r in entries.items():
    parent=reg[k]['parent_candidate_id']
    if (parent,seed) in entries and len(coords[(k,seed)]['D'])==len(coords[(parent,seed)]['D']):
        paired=entries[(parent,seed)]
        q=paired['properties']
        r.update(parent=parent,
            same_MSA_hash=bool(r['msa_sha256'] and paired['msa_sha256']==r['msa_sha256']),
            pose_vs_parent=c.design_pose(coords[(parent,seed)],coords[(k,seed)],'TL1A'),
            delta_score_vs_parent=c.score_deltas(r,paired),
            delta_property_vs_parent={n:r['properties'][n]-q[n] for n in ('pct','patch_A2')})
c25=ev/'two-track-calibration-20261125/independent/TL1A'
c25geo={x['id']:x for x in c.read(c25/'geometry.json')}
fold=c.read(c25/'fold-only/results.json')
complex_rows={x['candidate']:x for x in c.read(c25/'complex-observations.json')}
unassessed=[]
for n in (0,3):
    ident=f'tl1a_c25_boltz_design_{n}_0';sibling=f'tl1a_c25_boltz_design_{n}_1'
    a=c25geo[ident]; p=Path(a['source'])
    m=c.load_model(p)
    binder=m[a['binder_chain']]
    other=[chain.id for chain in m if chain.id!=binder.id]
    assert len(other)==3 and c.seq(binder)==reg[ident]['sequence']
    b=c25geo[sibling]
    fields=('anchor_contacts','target_residues','binder_residues','backbone_clashes','binder_backbone_burial_A2',
            'target_backbone_burial_A2','potential_new_glycosylation_sequons','geometry_pass')
    s=complex_rows[sibling]
    unassessed.append(dict(id=ident,source=str(p.relative_to(c.project)),source_sha256=c.sha(p),
                      sequence_sha256=reg[ident]['sequence_sha256'],sibling=sibling,
                      sequence_position_differences=sum(x!=y for x,y in zip(reg[ident]['sequence'],reg[sibling]['sequence'],strict=True)),
                      geometry={k:a[k] for k in fields},fold=fold[ident],sibling_fold=fold[sibling],
                      sibling_complex={k:s[k] for k in ('best_pair_min','worst_pair_min','hard_clash','to_design')},
                      raw_chain_labels=other))
out=dict(registry_status_counts=dict(Counter(x['status'] for x in reg.values())),
         draft_roster=list(csv.DictReader((c.project/'submissions/TL1A/20261126_v13/ROUND_ROSTER.tsv').open(),delimiter='\t')),
         archived_models=[dict(id=k,seed=int(n),**r) for (k,n),r in entries.items()],c25=unassessed)
c.dump(work/'archive-audit.json',out)
print(f"archived models {len(entries)}, c25 raw structures {len(unassessed)}",flush=True)

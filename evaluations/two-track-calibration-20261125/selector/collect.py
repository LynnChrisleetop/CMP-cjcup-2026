import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
import numpy as np

out=Path(__file__).resolve().parent
work=out.parent
evaluations=work.parent
prior=evaluations/'selector-data-20261125'
sys.path.insert(0,str(work/'bridge'))
import review as scorer

def read_json(path,default=None):
    return json.loads(path.read_text()) if path.exists() else default

def tsv(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def write(name, rows, columns=None):
    if columns is None:columns=sorted({k for row in rows for k in row})
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter='\t')
        w.writeheader()
        w.writerows(rows)

arms=[
 ('TL1A','TL1A-interface','selected.json','fixed_2_family'),
 ('IL7RA','IL7RA-surface','generated.json','independent_parent_family'),
 ('TL1A','independent/TL1A','geometry.json','BoltzGen'),
 ('IL7RA','independent/IL7RA','geometry.json','BoltzGen'),
 ('TL1A','tl1a-two-subunit/TL1A','geometry.json','BoltzGen'),
]
data=tsv(prior/'pre-complex-features.tsv')
examples={(r['target'],r['seq_sha256']):r for r in data}
manifest=[]
states=[]
aliases={}
outcomes=tsv(prior/'complex-proxy-labels.tsv')
for track,route,filename,default_family in arms:
    path=work/route
    rows=read_json(path/filename,[])
    selected=read_json(path/'selected.json',[])
    advanced={r['id'] for r in selected}
    states.append(dict(track=track,route=route,source_records=len(rows),
                       status=read_json(path/'gpu-state.json',read_json(path/'validation-state.json',{})).get('stage','pending')))
    fold_results={}
    for f in [*path.glob('fold-*/results.json'),*path.glob('fold-only/results.json')]:
        fold_results.update(read_json(f,{}))
    for row in rows:
        seq=row['sequence']
        signature=hashlib.sha256(seq.encode()).hexdigest()
        if row.get('sequence_sha256'):assert row['sequence_sha256']==signature
        cid=row['id']
        key=(track,signature)
        fold=fold_results.get(cid,{})
        record=dict(target=track,candidate_id=cid,seq_sha256=signature,
          source_run=f'{work.name}/{route}',method='BoltzGen' if default_family=='BoltzGen' else 'SolubleMPNN',
          provisional_scaffold_family=row.get('inferred_historical_family') or
            (f"{work.name}/{route}/{row.get('backbone','')}" if default_family=='BoltzGen' else default_family),
          length_aa=len(seq),hydrophobic_fraction=round(sum(a in 'AVILMFWYC' for a in seq)/len(seq),5),
          formal_charge_proxy=sum(a in 'KR' for a in seq)-sum(a in 'DE' for a in seq),
          cysteine_count=seq.count('C'),n_linked_sequons=len(re.findall('N[^P][ST]',seq)),
          geometry_pass=row.get('geometry_pass'),geometry_anchor_contacts=row.get('anchor_contacts'),
          geometry_target_contact_residues=row.get('target_residues'),geometry_binder_contact_residues=row.get('binder_residues'),
          geometry_binder_backbone_burial_A2=row.get('binder_backbone_burial_A2'),
          geometry_clash_count=row.get('backbone_clashes'),max_peptide_CN_A=row.get('max_peptide_CN_A'),
          single_fold_state='passed' if fold.get('passed') else 'failed' if fold else 'not_run',
          single_fold_plddt=fold.get('plddt'),single_fold_design_CA_RMSD_A=fold.get('design_CA_RMSD_A'),
          source=str((path/filename).relative_to(evaluations)),
          selected_before_monomer=cid in advanced)
        if key not in examples:examples[key]=record
        canonical=examples[key]['candidate_id']
        aliases[(track,cid)]=canonical
        manifest.append(dict(track=track,route=route,candidate=cid,canonical_candidate=canonical,
                             sequence_sha256=signature,source=record['source']))
    for f in sorted(path.glob('**/seed6[123]/*/result.json')):
        s=read_json(f)
        cid=f.parent.name
        if (track,cid) not in aliases:
            continue
        assert s['seed']==int(f.parent.parent.name[4:]) and s['samples']==1 and not s['templates']
        assert s['binder_msa']=='query only'
        raw=np.load(f.with_name('confidence-native.npz'))['pae_angstrom']
        v=scorer.scores(raw,track)
        outcomes.append(dict(target=track,candidate_id=aliases[(track,cid)],seed=s['seed'],
                             best_pair_min=v['best_pair_min'],weakest_pair_min=v['worst_pair_min'],
                             merged_min=v['merged_min'],kind='model_proxy_not_experiment',
                             source=str(f.relative_to(evaluations)),profile=s['protocol']))

feature_rows=list(examples.values())
unique_ids={(z['target'],z['candidate_id']) for z in outcomes}
counts=Counter(x['target'] for x in feature_rows)
coverage=dict(before=len(data),merged_unique_features=len(feature_rows),new_source_records=len(manifest),
              feature_rows_by_target=dict(counts),proxy_observations=len(outcomes),unique_labelled_candidates=len(unique_ids),
              labelled_candidates_by_target=dict(Counter(a for a,_ in unique_ids)),arm_states=states,
              model_training='deferred; selection-biased model proxy labels and insufficient independent group validation')
write('pre-complex-features.tsv',feature_rows)
write('proxy-labels.tsv',outcomes)
write('new-provenance.tsv',manifest)
(out/'coverage.json').write_text(json.dumps(coverage,indent=2)+'\n')
print(json.dumps(coverage))

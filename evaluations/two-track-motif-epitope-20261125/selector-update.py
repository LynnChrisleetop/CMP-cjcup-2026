import csv,json,hashlib,re
from pathlib import Path

work=Path(__file__).resolve().parent
older=work.parent/'two-track-calibration-20261125/selector'
out=work/'selector'
out.mkdir(exist_ok=True)
def read_tsv(path):
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(path,rows):
    fields=sorted(set().union(*(r.keys() for r in rows)))
    with path.open('w',newline='') as s:
        wr=csv.DictWriter(s,fields,delimiter='\t')
        wr.writeheader();wr.writerows(rows)
def read_json(path,default):
    return json.loads(path.read_text()) if path.is_file() else default
def digest(value):
    return hashlib.sha256(value.encode()).hexdigest()

prior=read_tsv(older/'pre-complex-features.tsv')
features={(r['target'],r['seq_sha256']):r for r in prior}
sources=[
    ('TL1A','TL1A/A','proposals.json','fixed_2_family'),
    ('TL1A','TL1A/B','proposals.json','RFD3 motif-scaffold'),
    ('IL7RA','IL7RA','geometry.json','BoltzGen alternate surface'),
]
for track,relative,source,family in sources:
    path=work/relative
    proposals=read_json(path/source,[])
    folds=read_json(path/'monomer/results.json',{})
    for r in proposals:
        seq=r['sequence']
        key=(track,digest(seq))
        fold=folds.get(r['id'],{})
        layout=r.get('geometry',{})
        prev=features.get(key)
        if prev is None:
            features[key]=dict(target=track,candidate_id=r['id'],seq_sha256=key[1],
                source_run=work.name+'/'+relative,provisional_scaffold_family=relative+'/'+str(r.get('backbone',r['source'])),
                method=family,length_aa=len(seq),hydrophobic_fraction=sum(ch in 'AVILMFWYC' for ch in seq)/len(seq),
                formal_charge_proxy=sum(ch in 'KR' for ch in seq)-sum(ch in 'DE' for ch in seq),
                cysteine_count=seq.count('C'),n_linked_sequons=len(re.findall('N[^P][ST]',seq)),
                geometry_pass=r.get('geometry_pass'),geometry_target_contact_residues=layout.get('target_residues'),
                geometry_binder_backbone_burial_A2=layout.get('binder_backbone_burial_A2'),
                single_fold_state='passed' if fold.get('passed') else 'failed' if fold else 'not_run',
                single_fold_plddt=fold.get('plddt'),single_fold_design_CA_RMSD_A=fold.get('design_CA_RMSD_A'),
                source=str((path/source).relative_to(work.parent)))
labels=read_tsv(older/'proxy-labels.tsv')
seen={x['source'] for x in labels}
identities={(v['target'],v['candidate_id']):k for k,v in features.items()}
for r in read_tsv(work/'model-observations.tsv'):
    cid=r['canonical_id']
    if (r['target'],cid) not in identities or r['source'] in seen:continue
    seen.add(r['source'])
    labels.append(dict(target=r['target'],candidate_id=cid,seed=r['seed'],best_pair_min=r['best_pair_min'],
         weakest_pair_min=r['worst_pair_min'],merged_min=r['merged_min'],
         kind='model_proxy_not_experiment',source=r['source'],profile=r['profile']))
write(out/'pre-complex-features.tsv',list(features.values()))
write(out/'model-proxy-labels.tsv',labels)
matched={(row['target'],row['candidate_id']) for row in labels if (row['target'],row['candidate_id']) in identities}
report=dict(total_features=len(features),matched_unique_proxy_candidates=len(matched),
    proxy_observations=len(labels),trained=False,
    reason='Sparse independent labels by target and scaffold; no experimentally labelled local task')
(out/'coverage.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report))

import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

out = Path(__file__).resolve().parent
evaluations = out.parent
old = evaluations / 'tl1a-rfd4-comparison-20261125'
follow = evaluations / 'tl1a-rfd4-confirmed-face-20261125'
il7 = evaluations / 'il7ra-independent-pilot-20261125'
seqcheck = follow / 'native-sequon-check'

def read(path, default=None):
    return json.loads(path.read_text()) if path.is_file() else default

def tsv(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

def write(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

arms = [
    ('TL1A', 'RFD3', old / 'rfd3_arm/generated.json', old / 'rfd3-screen-registry.tsv'),
    ('TL1A', 'RFD4', old / 'rfd4_arm/generated.json', old / 'rfd4-screen-registry.tsv'),
    ('TL1A', 'RFD4', follow / 'rfd4_arm/generated.json', follow / 'screen-registry.tsv'),
    ('IL7RA', 'BoltzGen', il7 / 'geometry.json', None),
]
fold_data = read(il7 / 'fold-only/results.json', {})
fold_data.update(read(seqcheck / 'ESM/fold-only/results.json', {}))
latin = set('ACDEFGHIKLMNPQRSTVWY')
features, test_rows = [], []
by_hash, aliases = {}, []
for target, generator, source, registrar in arms:
    supplemental = {r.get('screen_id', r['candidate_id']): r for r in tsv(registrar)} if registrar else {}
    arm = source.parent
    run = arm.parent.name if arm.name.endswith('_arm') else arm.name
    for raw in read(source, []):
        seq = raw['sequence']
        assert set(seq) <= latin
        digest = hashlib.sha256(seq.encode()).hexdigest()
        details = supplemental.get(raw['id'], {})
        cid = details.get('candidate_id', raw['id'])
        family = f"{run}/{generator}/{raw['backbone']}"
        fold = fold_data.get(cid, {})
        row = dict(target=target,candidate_id=cid,seq_sha256=digest,source_run=run,method=generator,
                   provisional_scaffold_family=family,length_aa=len(seq),
                   hydrophobic_fraction=round(sum(a in 'AVILMFWYC' for a in seq)/len(seq),5),
                   formal_charge_proxy=sum(a in 'KR' for a in seq)-sum(a in 'DE' for a in seq),
                   cysteine_count=seq.count('C'),n_linked_sequons=len(re.findall('N[^P][ST]',seq)),
                   geometry_pass=raw['geometry_pass'],
                   geometry_anchor_contacts=raw.get('hotspot_contacts',raw.get('patch_contacts')),
                   geometry_target_contact_residues=raw.get('target_contact_residues',
                       details.get('target_contact_residues',details.get('target_contacts_screen'))),
                   geometry_clash_count=raw.get('hard_clash',raw.get('clashes')),
                   max_peptide_CN_A=raw.get('max_CN_A',raw.get('max_peptide_CN_A')),
                   single_fold_state='passed' if fold.get('passed') else 'failed' if fold else 'not_run',
                   single_fold_plddt=fold.get('plddt'),single_fold_design_CA_RMSD_A=fold.get('design_CA_RMSD_A'),
                   source=str(source.relative_to(evaluations)))
        key = (target,digest)
        aliases.append(dict(target=target,seq_sha256=digest,source_candidate_id=cid,
                            provisional_scaffold_family=family,source=row['source']))
        if key not in by_hash:
            by_hash[key] = row
        elif by_hash[key]['single_fold_state'] == 'not_run' and row['single_fold_state'] != 'not_run':
            by_hash[key] = row

features = list(by_hash.values())
for alias in aliases:
    alias['canonical_candidate_id'] = by_hash[(alias['target'],alias['seq_sha256'])]['candidate_id']
canonical = {(x['target'],x['source_candidate_id']):x['canonical_candidate_id'] for x in aliases}
features_by_id={row['candidate_id']:row for row in features}
for r in read(il7/'registry.json',[]):
    cid=canonical.get(('IL7RA',r['candidate']),r['candidate'])
    if cid in features_by_id:
        test_rows.append(dict(target='IL7RA',candidate_id=cid,seed=r['seed'],best_pair_min=r['ipsae_min'],
                              weakest_pair_min='',merged_min='',kind='model_proxy_not_experiment',
                              source=str((il7/'registry.json').relative_to(evaluations))))
if (seqcheck/'paired-evaluations.tsv').exists():
    for r in tsv(seqcheck/'paired-evaluations.tsv'):
        cid=canonical.get(('TL1A',r['candidate_id']),r['candidate_id'])
        if cid in features_by_id:
            test_rows.append(dict(target='TL1A',candidate_id=cid,seed=r['seed'],best_pair_min=r['best_pair_min'],
                                  weakest_pair_min=r['worst_pair_min'],merged_min=r['merged_min'],
                                  kind='model_proxy_not_experiment',
                                  source=str((seqcheck/'paired-evaluations.tsv').relative_to(evaluations))))
write(out/'pre-complex-features.tsv',features)
write(out/'complex-proxy-labels.tsv',test_rows)
write(out/'feature-provenance.tsv',aliases)
labelled = {x['candidate_id'] for x in test_rows}
labelled_features = [x for x in features if x['candidate_id'] in labelled]
coverage = dict(input_design_records=len(aliases),duplicate_records=len(aliases)-len(features),feature_rows=len(features),returned_proxy_rows=len(test_rows),unique_labelled_candidates=len(labelled),
                features_per_target=Counter(x['target'] for x in features),
                labelled_per_target=Counter(x['target'] for x in labelled_features),
                geometry_failed=sum(not x['geometry_pass'] for x in features),
                without_complex_label=len(features)-len(labelled),
                labelled_provisional_families=len({x['provisional_scaffold_family'] for x in labelled_features}),
                family_split='scaffold lineage identifiers require cross-run structural clustering before model validation',
                training='not_started; sparse and selectively observed complex labels')
(out/'coverage.json').write_text(json.dumps(coverage,indent=2)+'\n')
print(json.dumps(coverage))

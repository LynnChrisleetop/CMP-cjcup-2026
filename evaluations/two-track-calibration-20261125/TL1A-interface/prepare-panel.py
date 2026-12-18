#!/usr/bin/env python3
import csv
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

work=Path(__file__).resolve().parent
root=work.parents[2]
evaluation=root/'evaluations'
parent_id='tl_prospective_fixed_2'
site=53
alphabet='ACDEFGHIKLMNPQRSTVWYX'
sources={
    56:evaluation/'two-track-surface-followup-20261125'/f'TL1A/refold/seed56/{parent_id}/model.pdb',
    59:evaluation/'two-track-symmetry-review-20261125'/f'TL1A/refold/seed59/{parent_id}/model.pdb',
}
mpnn_results={seed:work/f'mpnn-seed{seed}'/'conditional_probs_only/model.npz' for seed in sources}
design_hashes={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in sources.items()}
registry=root/'registry/candidates.tsv'
with registry.open(newline='') as handle:
    candidates=list(csv.DictReader(handle,delimiter='\t'))
known={item['sequence']:item['candidate_id'] for item in candidates if item.get('sequence')}
parent=next(item['sequence'] for item in candidates if item['candidate_id']==parent_id)
parser=PDBParser(QUIET=True)
for seed,file in sources.items():
    model=parser.get_structure('parent',file)[0]
    assert ''.join(seq1(r.resname) for r in model['D'])==parent
assert len(parent)==80 and parent[site-1]=='A'

probs={}
for seed,path in mpnn_results.items():
    with np.load(path) as data:
        index=np.flatnonzero(data['design_mask'])
        assert ''.join(alphabet[q] for q in data['S'][index])==parent
        values=np.exp(data['log_p'][:,index[site-1],:]).mean(axis=0)
        probs[seed]={letter:float(score) for letter,score in zip(alphabet,values) if letter!='X'}
scored=[dict(aa=aa,p_seed56=probs[56][aa],p_seed59=probs[59][aa],
            geom_mean=math.sqrt(probs[56][aa]*probs[59][aa])) for aa in alphabet if aa!='X']
scored.sort(key=lambda item:(-item['geom_mean'],item['aa']))

def sequence_hash(s):
    return hashlib.sha256(s.encode()).hexdigest()

def row(tid,seq,edits,role):
    return dict(id=tid,sequence=seq,sequence_sha256=sequence_hash(seq),edits=edits,
                source=str(sources[59]),binder_chain='D',parent_id=parent_id,role=role)

proposed=[]
for group,a,b in [('two_carbon_polar_side_chain','E','Q'),('one_carbon_polar_side_chain','D','N')]:
    for aa in (a,b):
        sequence=parent[:site-1]+aa+parent[site:]
        assert [i for i,(x,y) in enumerate(zip(parent,sequence),1) if x!=y]==[site] and len(sequence)==80
        assert set(sequence)<=set(alphabet)-{'X'}
        assert re.findall(r'N[^P][ST]',sequence)==re.findall(r'N[^P][ST]',parent)
        assert sequence not in known,(aa,known[sequence])
        record=row(f'tl_fixed2_next_a53{aa.lower()}',sequence,[f'A{site}{aa}'],'controlled_variant')
        record['comparison_group']=group
        record['mpnn']=next(q for q in scored if q['aa']==aa)
        proposed.append(record)
assert len({r['sequence_sha256'] for r in proposed})==len(proposed)==4
parent_row=row(parent_id,parent,[],'unmodified_parent')
(work/'selected.json').write_text(json.dumps(proposed,indent=2)+'\n')
(work/'panel.json').write_text(json.dumps([parent_row]+proposed,indent=2)+'\n')
hypothesis=dict(
    parent=parent_id,
    mutable_sites_1based=[site],
    factor='terminal carboxylate vs neutral amide at the weak secondary-subunit contact, at each of two matched linker lengths',
    evidence=dict(reference_contacts='fixed_2 seeds 56 and 59, symmetry mapped',
        secondary_target_residue_local_index1=117,secondary_target_residue_name='TYR',
        nearest_heavy_A={'56':2.51,'59':3.89},
        common_pair_PAE_A={'56':[7.5499215,5.4512377],'59':[7.5116668,5.6667318]}),
    restrictions=['one substitution per sequence','unchanged positions 55 and 56','no new N-linked sequon',
                  'no exact match in checked global candidate registry snapshots'],
    selection={
       'A53E/A53Q':'Longer matched carboxylate/amide pair, both higher conditional geometric mean than parent',
       'A53D/A53N':'Shorter matched carboxylate/amide pair. Asp is a deliberate chemistry comparator at approximately the parent probability, Asn exceeds parent.',
       'G/S':'already present in nearby archived sequences',
       'interpretation':'conditional model sequence support is descriptive and does not establish pose, score improvement, or binding affinity'},
    archive_digest={'parent_structures':{str(sources[k].relative_to(root)):v for k,v in design_hashes.items()},
        'mpnn_inputs':{str(p.relative_to(work)):hashlib.sha256(p.read_bytes()).hexdigest() for p in mpnn_results.values()},
        'registry':hashlib.sha256(registry.read_bytes()).hexdigest()},
    cpu_mpnn=dict(weights='soluble v_48_020',seed=41,method='conditional probability with other sequence positions held fixed'),
    all_site53_probabilities=scored,
    stage='ready_for_fold_screen',
)
(work/'interface-factor.json').write_text(json.dumps(hypothesis,indent=2,allow_nan=False)+'\n')
for p in proposed:
    m=p['mpnn']
    print(p['id'],p['edits'],round(m['p_seed56'],5),round(m['p_seed59'],5))

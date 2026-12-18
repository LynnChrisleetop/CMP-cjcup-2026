from __future__ import annotations

import csv,hashlib,json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,PDBIO
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

r=Path(__file__).resolve().parent
ev=r.parents[1]
project=ev.parent
baseline=ev/'two-track-calibration-20261125/IL7RA-surface/inference/seed62/il7_long_design_7_1/model.pdb'
circular=ev/'two-track-mechanism-switch-20261127/IL7RA/circular/inverse/cycle_79_0/il7ra_switch_cp_cycle_79_0_1.pdb'
cases={'lead':(baseline,'il7_long_design_7_1'),'cp79':(circular,'il7ra_switch_cp_cycle_79_0_1')}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seq(chain):return ''.join(seq1(a.resname) for a in chain if 'CA' in a)
def atoms(e):return np.array([a.coord for a in e.get_atoms() if a.element not in ('D','H')])
P=PDBParser(QUIET=True)
target=(ev/'two-track-calibration-20261125/bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1]
fixed={}
for key,(source,parent) in cases.items():
    m=P.get_structure(key,source)[0]
    assert list(m.child_dict)==['A','D'] and len(m['A'])==219 and seq(m['A'])==target
    b=m['D']
    assert [q.id[1] for q in b]==list(range(1,len(b)+1))
    near=atoms(m['A'])
    mask=[a.id[1] for a in b if cdist(atoms(a),near).min()<=5]
    # Preserve existing contact identities. Chain A is non-designable in both arms.
    assert 0<len(mask)<len(b),(key,mask,len(b))
    # Both tools receive byte-identical structure with nonfixed binder side chains removed.
    for res in b:
        if res.id[1] in mask:continue
        for a in list(res):
            if a.name not in {'N','CA','C','O'}:res.detach_child(a.name)
    d=r/'inputs'
    d.mkdir(exist_ok=True)
    o=d/f'{key}.pdb'
    io=PDBIO();io.set_structure(m);io.save(str(o))
    fixed[key]=dict(source=str(source),source_sha256=sha(source),source_chain_D=seq(b),conditioned_input=str(o),
                   conditioned_input_sha256=sha(o),length=len(b),parent=parent,fixed_residues=mask,
                   mutable_residues=[a.id[1] for a in b if a.id[1] not in mask])
seed_set=[120,121,122]
with (project/'registry/evaluations.tsv').open() as fh:
    old=[a for a in csv.DictReader(fh,delimiter='\t') if a['target_id']=='IL7RA' and a['seed'] in list(map(str,seed_set))]
assert not old,old
config=dict(preregister=dict(seeds=seed_set,protocol='paper_schedule',absolute_ipSAE_min=.55,pose_RMSD_max_A=3,
        pose_Jaccard_min=.60,max_screen_per_arm=1,comparison_with_7_1='same seed absolute and paired evidence'),
        groups_uniprot=[[75,77,79],[158,159,161]],alignment_core_uniprot=list(range(30,101))+list(range(130,206)),
        mpnn=dict(samples_per_arm_per_backbone=2,seed=17121,temperature=.18,
                  omit_amino_acid='C',interface_fixed_distance_A=5.0,side_chain_context=True,design_chain='D'),
        input_by_backbone=fixed)
(r/'generation-inputs.json').write_text(json.dumps(config,indent=2)+'\n')
for key,q in fixed.items():print(key,q['length'],len(q['fixed_residues']),len(q['mutable_residues']))

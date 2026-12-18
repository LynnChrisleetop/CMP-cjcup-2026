from pathlib import Path
import csv,hashlib,json
import numpy as np
from Bio.PDB import PDBIO,PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
here=Path(__file__).resolve().parent
w=here/'tail-contrast'
old=here/'fixed-backbone'
source=json.loads((old/'panel.json').read_text())[0]
found=json.loads((old/'pose-deviation-audit.json').read_text())[0]
assert source['id']==found['id'] and found['seed']==69
tail=found['per_residue_A'][72:]
assert len(tail)==8 and min(tail)>5 and max(found['per_residue_A'][:72])<=3
P=PDBParser(QUIET=True)
r=P.get_structure('archive_design',source['source'])[0]
complex_path=old/'inference'/'seed69'/source['id']/'model.pdb'
pred=P.get_structure('first_screen',complex_path)[0]
q=[a.coord for j in range(73,81) for a in pred['D'][j] if a.element not in ('H','D')]
t=[a.coord for ch in 'ABC' for a in pred[ch].get_atoms() if a.element not in ('H','D')]
clearance=float(cdist(q,t).min())
assert clearance>12
rseq=''.join(seq1(z.resname) for z in r['D'])
assert rseq==source['sequence']
for j in range(73,81):r['D'].detach_child((' ',j,' '))
p=w/'trimmed-original-design.pdb';io=PDBIO();io.set_structure(r);io.save(str(p))
seq=rseq[:72]
known={v['sequence'] for v in csv.DictReader((here.parents[2]/'registry/candidates.tsv').open(),delimiter='\t')}
assert seq not in known
item=dict(source,id='tl_dualmotif69_2_variant1_tail72',sequence=seq,sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),source=str(p),source_model=str(p),role='fixed_backbone_tail_truncation_diagnostic',nomination_role='preregistered_single_variant',design_parent=source['id'],stage='ready_for_monomer')
for name in ('panel.json','ledger-proposals.json'):(w/name).write_text(json.dumps([item],indent=2)+'\n')
audit=dict(source_candidate=source['id'],predeclared_reference='Prior unmodified design cropped to residues 1–72; reference coordinates unchanged',discarded_residues=[73,80],minimum_discarded_predicted_target_distance_A=clearance,maximum_retained_pose_error_A=max(found['per_residue_A'][:72]),discarded_pose_error_min_A=min(tail),new_first_screen_seed=72,frozen_pose_threshold_A=3.0)
(w/'mechanistic-preregistration.json').write_text(json.dumps(audit,indent=2)+'\n')
print(audit)

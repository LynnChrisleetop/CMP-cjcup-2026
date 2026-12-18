import csv,hashlib,json,re
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser,PDBIO
from Bio.SeqUtils import seq1,seq3
w=Path(__file__).resolve().parent
out=w/'property-pair'
e=w.parents[1]
parent=json.loads((e/'two-track-dual-glycan-20261126/TL1A/tail-contrast/panel.json').read_text())[0]
known={r['sequence'] for r in csv.DictReader((e.parent/'registry/candidates.tsv').open(),delimiter='\t')}
audit=json.loads((w/'position-audit.json').read_text())
alph='ACDEFGHIKLMNPQRSTVWYX'
proof={}
panel=[]
for j in (47,64):
 seq=parent['sequence']
 native=seq[j-1]
 assert native=={47:'I',64:'L'}[j]
 probabilities={}
 for seed in (72,73,74):
  file=next((w/'mpnn-cpu'/f'seed{seed}'/'conditional_probs_only').glob('*.npz'))
  with np.load(file) as z:
   assert z['design_mask'][j-1] and alph[z['S'][j-1]]==native
   p=np.exp(z['log_p'][:,j-1]).mean(0)
   probabilities[str(seed)]={a:float(p[alph.index(a)]) for a in alph}
 assert min(v['V'] for v in probabilities.values())>=.05
 proposed=seq[:j-1]+'V'+seq[j:]
 assert proposed not in known and not re.search(r'N[^P][ST]',proposed)
 assert sum(a!=b for a,b in zip(proposed,seq))==1 and j not in audit['protected_positions']
 ref=PDBParser(QUIET=True).get_structure('tail_reference',parent['source'])[0]
 assert ''.join(seq1(x.resname) for x in ref['D'])==seq
 res=ref['D'][j]
 for atom in list(res):
  if atom.name not in {'N','CA','C','O'}:res.detach_child(atom.id)
 res.resname=seq3('V').upper()
 cid=f'tl_tail72_patch_{native.lower()}{j}v'
 fname=out/f'{cid}.pdb'
 io=PDBIO();io.set_structure(ref);io.save(str(fname))
 panel.append(dict(parent,id=cid,sequence=proposed,sequence_sha256=hashlib.sha256(proposed.encode()).hexdigest(),
  source=str(fname),source_model=str(fname),parent=parent['id'],parent_id=parent['id'],
  role='tail72_single_site_patch',stage='pre_registered_single_site_property_contrast'))
 proof[cid]=dict(position=j,reference=native,replacement='V',positions_changed=1,probabilities=probabilities,
  minimal_target_clearance_A=min(r['sites'][str(j)]['closest_to_target_A'] for r in audit['models']),
  atom_removal_proxy_A2={r['seed']:r['atom_group_deletion_proxies_A2'][str(j)] for r in audit['models']})
for f in ('panel.json','ledger-proposals.json'):
 (out/f).write_text(json.dumps(panel,indent=2)+'\n')
(out/'extra-controls.json').write_text(json.dumps(['tl_prospective_fixed_2'])+'\n')
(w/'selection-audit.json').write_text(json.dumps(dict(selection_rule='Two predeclared patch bridges; choose valine when SolubleMPNN conditional probability >=.05 across all 3 archived backbones, site untouched in other candidate.',same_family=True,control=parent['id'],secondary_control='tl_prospective_fixed_2',proof=proof),indent=2)+'\n')
print([x['id'] for x in panel])

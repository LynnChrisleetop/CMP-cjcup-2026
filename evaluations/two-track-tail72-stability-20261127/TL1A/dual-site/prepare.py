from pathlib import Path
from Bio.PDB import PDBIO,PDBParser
from Bio.SeqUtils import seq1
import csv,hashlib,json,re

w=Path(__file__).resolve().parent
project=w.parents[3]
base=json.loads((w.parent/'plan.json').read_text())
existing=next(x for x in base['nominees'] if x['id']=='tl_stability_tail72_k54q')
q=existing['sequence']
assert q[29]=='R' and q[53]=='Q'
variant=q[:29]+'K'+q[30:]
assert not re.search(r'N[^P][ST]',variant) and 'C' not in variant
assert not any(r['sequence']==variant for r in csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t'))
assert not any(r['seed'] in ('132','133','134') for r in csv.DictReader((project/'registry/evaluations.tsv').open(),delimiter='\t'))
diagnostics=json.loads((w/'audit.json').read_text())
assert min(x['conditional_probabilities']['K'] for x in diagnostics.values())>=.10
src=Path(diagnostics['123']['source'])
pdb=PDBParser(QUIET=True).get_structure('q',src)[0]
assert ''.join(seq1(r.resname) for r in pdb['D'])==q
mapped=pdb['D'][30]
for atom in list(mapped):
    if atom.name not in ('N','CA','C','O'):mapped.detach_child(atom.name)
mapped.resname='LYS'
id='tl_stability_tail72_k54q_r30k'
out=w/f'{id}.pdb'
io=PDBIO()
io.set_structure(pdb)
io.save(str(out))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
row=dict(id=id,comparator=existing['id'],binder_chain='D',sequence=variant,
         sequence_sha256=hashlib.sha256(variant.encode()).hexdigest(),
         source=str(out.relative_to(project)),design_reference_sha256=sha(out))
base.update(screen_seed=132,holdout_seeds=[133,134],nominees=[row],controls=[*base['controls'],existing['id']],
    mechanistic_parent=existing['id'],mechanistic_parent_sequence=q,
    matched_score_tolerance_applies_to=['native_tail72','Q54'],
    reference_only=True,geometry='test immediate local change at R30 next to previously observed NH1 clash paired with Q54 condition',
    source_q54_model=str(src.relative_to(project)),source_q54_model_sha256=sha(src))
(w/'plan.json').write_text(json.dumps(base,indent=2)+'\n')

from pathlib import Path
import csv,hashlib,json,re
import numpy as np
from Bio.PDB import PDBIO,PDBParser
from Bio.SeqUtils import seq1,seq3

work=Path(__file__).resolve().parent
project=work.parents[2]
parent='tl_dualmotif69_2_variant1_tail72'
fixed='tl_prospective_fixed_2'
reg=list(csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t'))
known={r['sequence'] for r in reg}
previous=[r['evaluation_id'] for r in csv.DictReader((project/'registry/evaluations.tsv').open(),delimiter='\t') if r['seed'] in ('123','124','125')]
assert not previous,previous
seq=next(r['sequence'] for r in reg if r['candidate_id']==parent)
audit=json.loads((work/'interface-audit.json').read_text())
reference=project/audit['84']['source']/'model.pdb'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
alph='ACDEFGHIKLMNPQRSTVWYX'
noms=[]
details=[]
for replacement,reason in [
  ('G','atom-ablation hypothesis: removing C-beta clears the raw clash at both prior seeds while retaining most reference contacts; low SolubleMPNN support examined via fresh monomer gate'),
  ('Q','top conditional architecture-preserving variant; keeps C-beta but changes terminal local polar interactions without assuming that shortening will remove the clash'),
]:
    position=54
    assert seq[position-1]=='K'
    new=seq[:position-1]+replacement+seq[position:]
    assert new not in known and not re.search(r'N[^P][ST]',new) and 'C' not in new
    numeric={}
    for seed in (84,112,119):
        source=next((work/'mpnn'/str(seed)/'conditional_probs_only').glob('*.npz'))
        with np.load(source) as z:
            assert alph[z['S'][position-1]]=='K'
            numeric[str(seed)]=float(np.exp(z['log_p'][:,position-1,alph.index(replacement)]).mean())
    parsed=PDBParser(QUIET=True).get_structure('m',reference)[0]
    assert ''.join(seq1(x.resname) for x in parsed['D'])==seq
    residue=parsed['D'][position]
    residue.resname=seq3(replacement).upper()
    for atom in list(residue):
        if atom.name not in {'N','CA','C','O'}:
            residue.detach_child(atom.id)
    id=f'tl_stability_tail72_k54{replacement.lower()}'
    modified=work/(id+'.pdb')
    io=PDBIO()
    io.set_structure(parsed)
    io.save(str(modified))
    noms.append(dict(id=id,comparator=parent,binder_chain='D',sequence=new,
                     sequence_sha256=hashlib.sha256(new.encode()).hexdigest(),source=str(modified.relative_to(project)),
                     design_reference_sha256=sha(modified)))
    details.append(dict(candidate_id=id,prediction_scope='one-residue contrast',reason=reason,conditional_probabilities=numeric,
                        imputed_reference_has_missing_mutated_sidechain=True))
cfg=dict(screen_seed=123,holdout_seeds=[124,125],profile='history',nominees=noms,controls=[parent,fixed],
         prior_reference_84=str(reference.relative_to(project)),prior_reference_84_sha256=sha(reference),
         old_clash_reference_112=audit['112']['source']+'/model.pdb',control_always_runs_while_nominee_active=True,
         primary_gate=dict(max_binder_rmsd_A=3.,minimum_contact_jaccard=.6,max_hard_overlaps=0,max_matched_parent_score_loss=.020,
                           raw_focus_min_A=None),
         monomer_gate=dict(minimum_mean_plddt=70,maximum_own_design_ca_rmsd_A=4),
         dimensions='complete TL1A trimer 3x180, standard target MSA, binder query only, one sample, no template or coordinate initialization',
         focus='Binder residue54 nearest heavy atom to Tyr117 in the equivalent physical protomer, with raw CB/CG distances where present',
         property_followup='Retain isolated hydrophobic exposure, largest patch, N133/N229 and novelty for a separate preflight after blinded review.',
         radius_sensitivity_A=[4,5,6],near_site_reporting_threshold_A=2.2)
(work/'plan.json').write_text(json.dumps(cfg,indent=2)+'\n')
(work/'nomination-audit.json').write_text(json.dumps(details,indent=2)+'\n')
print([(x['candidate_id'],x['conditional_probabilities']) for x in details])

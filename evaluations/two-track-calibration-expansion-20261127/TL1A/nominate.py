from pathlib import Path
import csv,hashlib,json,re
import numpy as np
from Bio.PDB import PDBIO,PDBParser
from Bio.SeqUtils import seq3

w=Path(__file__).resolve().parent
project=w.parents[2]
audit=json.loads((w/'ensemble-site-audit.json').read_text())
choices={'fixed2':(15,'E'),'tail72':(48,'E'),'alt80':(30,'E')}
reg=list(csv.DictReader((project/'registry/candidates.tsv').open(),delimiter='\t'))
known={r['sequence'] for r in reg}
assert all(r['seed'] not in ('112','113','114') for r in csv.DictReader((project/'registry/evaluations.tsv').open(),delimiter='\t'))
findings=[]
noms=[]
alphabet='ACDEFGHIKLMNPQRSTVWYX'
for family,(position,replacement) in choices.items():
    row=audit[family]
    prev=row['original']
    before=prev[position-1]
    seq=prev[:position-1]+replacement+prev[position:]
    assert seq not in known and 'C' not in seq and not re.search('N[^P][ST]',seq)
    details=next(r for r in row['cpu_top'] if r['position']==position)
    if position in row['locked_sites'] or before==replacement:
        raise ValueError(f'locked site {family}:{position}')
    probs=[]
    for i in range(2):
        f=next((w/'conditional'/f'{family}-{i}'/'conditional_probs_only').glob('*.npz'))
        with np.load(f) as mat:
            assert mat['design_mask'][position-1] and alphabet[mat['S'][position-1]]==before
            p=np.exp(mat['log_p'][:,position-1]).mean(0)
            probs.append(float(p[alphabet.index(replacement)]))
    assert min(probs)>=.10
    ref=project/row['models'][0]['source']
    model=PDBParser(QUIET=True).get_structure('comparison',ref)[0]
    r=model['D'][position]
    r.resname=seq3(replacement).upper()
    for atom in list(r):
        if atom.name not in ('N','CA','C','O'):r.detach_child(atom.id)
    name=f'tl_calexp_{family}_{before.lower()}{position}{replacement.lower()}'
    dest=w/f'{name}.pdb'
    out=PDBIO()
    out.set_structure(model)
    out.save(str(dest))
    noms.append(dict(id=name,family=family,lane='property',comparator=row['parent'],binder_chain='D',sequence=seq,
        sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),source=str(dest.relative_to(project)),
        design_reference_sha256=hashlib.sha256(dest.read_bytes()).hexdigest()))
    findings.append(dict(name=name,parent=row['parent'],position=position,from_aa=before,to_aa=replacement,
        structure_context=details,conditional_probability_anchors=probs,archived_raw_sources=[x['source'] for x in row['models']],
        rationale='Replace an exposed hydrophobic contribution by a locally tolerated acidic side chain. Distal in both aligned archived full trimers; all other positions fixed.'))
plan=dict(screen_seed=112,holdout_seeds=[113,114],profile='history',candidates=noms,
      controls=[q['comparator'] for q in noms],max_binder_RMSD_A=3.,min_contact_jaccard=.60,
      property_max_score_loss=.020,monomer=dict(min_mean_plddt=70,max_own_design_RMSD_A=4.0),
      full_complex='intact TL1A A/B/C with standard target MSA; binder query-only; no starting coordinates or template',
      raw_structure_overlap_cutoff_A=1.5,postcheck=['glycans','developability','novelty'])
(w/'archive-plan.json').write_text(json.dumps(plan,indent=2)+'\n')
(w/'selection-audit.json').write_text(json.dumps(findings,indent=2)+'\n')
print([(x['name'],x['conditional_probability_anchors']) for x in findings],flush=True)

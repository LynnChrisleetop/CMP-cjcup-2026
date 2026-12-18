from pathlib import Path
import json,re,sys
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis

root=Path(__file__).resolve().parents[2]
arm=Path(sys.argv[1])
outfile=arm/'developability-review.json'
decisions=json.loads((arm/'decisions.json').read_text())
parser=PDBParser(QUIET=True)
sasa=ShrakeRupley(n_points=100)
seeds=(46,47)

def metrics(path):
    model=parser.get_structure(path.parent.name,path)[0]
    binder=model['D']
    sequence=''.join(seq1(res.resname) for res in binder)
    analysis=ProteinAnalysis(sequence)
    sasa.compute(model,level='R')
    bound_area=sum(res.sasa for res in binder)
    apo=binder.copy()
    sasa.compute(apo,level='R')
    total=sum(res.sasa for res in apo)
    hydro=sum(res.sasa for res in apo if seq1(res.resname) in 'AVILMFWYC')
    return dict(pI=analysis.isoelectric_point(),GRAVY=analysis.gravy(),
        charge_pH7_4=analysis.charge_at_pH(7.4),instability_proxy=analysis.instability_index(),
        isolated_binder_SASA_A2=total,hydrophobic_residue_SASA_fraction=hydro/total,
        buried_binder_SASA_A2=total-bound_area,binder_cys=sequence.count('C'),
        binder_NXS_T_sequons=[m.start()+1 for m in re.finditer(r'(?=N[^P][ST])',sequence)])
    
passed=[row for row in decisions if row.get('passed')]
controls={}
if passed:
    for panel,cid in [('tl1a-i79t-recurrent-interface-20261123','tl_i79t_contact_53A'),('tl1a-alternate-helix-surface-20261123','tl_alt28_surface_79T')]:
        controls[cid]={seed:metrics(root/'evaluations'/panel/'contact_retained/ESM'/f'seed{seed}'/cid/'model.pdb') for seed in seeds}
    control_52=root/'evaluations/tl1a-solublempnn-surface-20261123/contact_retained/a100_seed52/seed52/tl_i79t_contact_53A/model.pdb'
    if control_52.exists():
        controls['tl_i79t_contact_53A'][52]=metrics(control_52)
rows={}
for row in passed:
    sid=row['id']
    rows[sid]={seed:metrics(arm/'ESM'/f'seed{seed}'/sid/'model.pdb') for seed in (*seeds,52)}
outfile.write_text(json.dumps(dict(controls=controls,candidates=rows,scope='Structure and sequence proxies only; derived from confirmed ESMFold2 poses.'),indent=2))

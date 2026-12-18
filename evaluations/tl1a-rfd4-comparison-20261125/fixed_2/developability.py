from pathlib import Path
import json,re
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
parser=PDBParser(QUIET=True)
sasa=ShrakeRupley(n_points=100)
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
    

p=Path(__file__).resolve().parents[3]
r=p/'evaluations/tl1a-prospective-20261123'
ids=('tl_prospective_fixed_2','tl_i79t_contact_53A','tl_solmpnn_a11e_a14r')
out={str(i):{c:metrics(r/f'seed{i}'/c/'model.pdb') for c in ids} for i in (46,54)}
Path(__file__).with_name('developability.json').write_text(json.dumps(out,indent=2))

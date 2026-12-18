from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
sel=json.loads((r/'fold-rescue/selected.json').read_text())
plan=json.loads((r/'plan.json').read_text())
ref=PDBParser(QUIET=True).get_structure('b',sel[0]['backbone'])[0]
target=np.array([a.coord for c in ref if c.id!='D' for a in c.get_atoms() if a.element not in ['H','D']])
positions=[i for i,res in enumerate(ref['D'],1) if cdist(np.array([a.coord for a in res if a.element not in ['H','D']]),target).min()<5]
original=plan['sequences']['v14_rfd3_alt_01']
out=[]
mono=json.loads((r/'fold-rescue/monomer-results.json').read_text())
for s in sel:
 q=[x for x in mono if x['id']==s['id']]
 out.append({'id':s['id'],'context':s['context'],'design_interface_positions_5A':positions,'mutated_positions_vs_alt01':[i for i,(a,b) in enumerate(zip(original,s['sequence']),1) if a!=b],'mutated_design_interface_positions_vs_alt01':[i for i in positions if original[i-1]!=s['sequence'][i-1]],'two_model_fold_recovery_pass':len(q)==2 and all(x['pLDDT']>=80 and x['CA_RMSD_to_new_epitope_beta_backbone_A']<=2.5 for x in q),'monomer_min_pLDDT':min(x['pLDDT'] for x in q),'monomer_max_RMSD_A':max(x['CA_RMSD_to_new_epitope_beta_backbone_A'] for x in q)})
(r/'fold-rescue/sequence-structure-analysis.json').write_text(json.dumps(out,indent=2))
print('Designed interface positions:',positions)
for x in out:print(x['id'],x['context'],x['two_model_fold_recovery_pass'],len(x['mutated_design_interface_positions_vs_alt01']))

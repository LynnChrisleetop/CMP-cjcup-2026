from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
from colabdesign.af.prep import prep_pdb
from colabdesign.shared.prep import prep_pos
p=Path(__file__).resolve().parents[2];r=Path(__file__).resolve().parent
src=p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb'
m=PDBParser(QUIET=True).get_structure('source',src)[0];rr=[q for ch in m for q in ch if 'CA' in q]
f=prep_pdb(str(src),chain='A,B,C',ignore_missing=[True]*3)
positions=prep_pos('A35,A36,A37,A38,A39',**f['idx'])['pos']
report={'parsed_target_residues':len(f['residue_index']),'hotspot_zero_based_positions':np.asarray(positions).tolist(),'hotspot_mapping':[{'chain':str(f['idx']['chain'][i]),'residue':int(f['idx']['residue'][i])} for i in positions],'structures':[]}
for sf in sorted((p/'runs/TL1A/a100-pilot-20261117T132915/artifacts/design/Trajectory/Clashing').glob('*.pdb')):
 model=PDBParser(QUIET=True).get_structure('x',sf)[0];t=[q for q in model['A'] if 'CA' in q];b=[q for q in model['B'] if 'CA' in q]
 assert len(t)==len(rr) and all(a.resname==c.resname for a,c in zip(t,rr))
 d=cdist([x['CA'].coord for x in t],[x['CA'].coord for x in b]);pairs=np.argwhere(d<2.5)
 report['structures'].append({'file':sf.name,'target_sequence_order_matches':True,'hotspot_min_ca_distance_to_binder':[float(d[i].min()) for i in positions],'clashes':[{'original_target_chain':rr[i].get_parent().id,'original_target_residue':rr[i].id[1],'binder_residue':b[j].id[1],'ca_distance':float(d[i,j])} for i,j in pairs]})
(r/'input-and-hotspot-audit.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))

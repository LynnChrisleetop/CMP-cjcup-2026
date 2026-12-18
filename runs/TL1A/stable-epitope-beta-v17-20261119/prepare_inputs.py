from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
st=PDBParser(QUIET=True).get_structure('t',r/'inputs/target_core_ABC.pdb')[0];heavy=np.array([a.coord for a in st.get_atoms() if a.element not in ['H','D']])
specs={};audit=[]
for name,upos in [('stableQE',[221,222]),('stableDI',[232,233]),('stableKN',[129,130])]:
 pos=[i-71 for i in upos];xyz=np.array([st['A'][i]['CB'].coord for i in pos]);center=xyz.mean(0)
 near=heavy[(np.linalg.norm(heavy[:,None,:]-xyz[None,:,:],axis=-1)<12).any(axis=1)]
 normal=center-near.mean(0);normal/=np.linalg.norm(normal);offset=10;origin=center+normal*offset
 while np.linalg.norm(heavy-origin,axis=1).min()<7 and offset<18:offset+=2;origin=center+normal*offset
 assert np.linalg.norm(heavy-origin,axis=1).min()>=7
 specs['newpatch80_'+name]={'input':'target_core_ABC.pdb','contig':'80-80,/0,A17-180,/0,B17-180,/0,C17-180','select_hotspots':{'A'+str(i):'CB' for i in pos},'ori_token':origin.tolist()}
 audit.append({'condition':name,'UniProt_anchors':upos,'PDB_anchors':pos,'origin':origin.tolist(),'normal_offset_A':offset,'minimum_origin_to_target_distance_A':float(np.linalg.norm(heavy-origin,axis=1).min())})
(r/'inputs/rfd3-inputs.json').write_text(json.dumps(specs,indent=2));(r/'inputs/geometry-conditions.json').write_text(json.dumps(audit,indent=2))
print(json.dumps(audit,indent=2))

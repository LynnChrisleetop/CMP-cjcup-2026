
from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;full=(r.parent/'af2-independent-beta-v16-20261119/target.fasta').read_text().splitlines()[1];rows=[]
for x in json.loads((r/'parents-v2.json').read_text()):
 m=PDBParser(QUIET=True).get_structure('p',x['input_pdb'])[0]
 assert ''.join(seq1(z.resname) for z in m['A'])==full[16:]
 bh=np.array([a.coord for z in m['D'] for a in z if a.element not in ['H','D']])
 for pos,idx in zip(x['hotspot_uniprot'],x['hotspot_residues']):
  z=m[x['hotspot_chain']][idx];assert idx==pos-87 and seq1(z.resname)==full[pos-72]
  dist=float(cdist(bh,np.array([a.coord for a in z if a.element not in ['H','D']])).min());assert dist<5.5
  rows.append({'parent':x['backbone_id'],'UniProt_position':pos,'PDB_chain':x['hotspot_chain'],'PDB_residue':idx,'amino_acid':seq1(z.resname),'parent_min_heavy_distance_A':dist,'mapping_verified':True})
(r/'hotspot-mapping-audit.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))

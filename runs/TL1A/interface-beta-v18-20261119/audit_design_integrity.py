
from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
parents={x['id']:x for x in json.loads((r/'parents.json').read_text())};rows=[]
target=(r.parent/'af2-independent-beta-v16-20261119/target.fasta').read_text().splitlines()[1]
for x in json.loads((r/'fold-screen-selection.json').read_text()):
 parent=parents[x['parent_id']]
 p=parser.get_structure('p',parent['backbone'])[0];q=parser.get_structure('q',x['backbone'])[0]
 seq=''.join(seq1(res.resname) for res in q['D']);assert seq==x['sequence']
 assert all(a==b for i,(a,b) in enumerate(zip(parent['sequence'],seq),1) if i not in x['mutable_positions'])
 for ch in ['A','B','C']:
  assert ''.join(seq1(res.resname) for res in q[ch])==target[16:]
  a=np.array([res['CA'].coord for res in p[ch]]);b=np.array([res['CA'].coord for res in q[ch]])
  assert np.max(np.abs(a-b))<.002
 a=np.array([res['CA'].coord for res in p['D']]);b=np.array([res['CA'].coord for res in q['D']])
 maxdist=float(np.max(np.abs(cdist(a,a)-cdist(b,b))));assert maxdist<.005
 sites=json.loads((r/'docked'/x['backbone_id']/'mutable-site-audit.json').read_text())
 assert all(sites['residue_SASA'][i-1]>=20 for i in x['mutated_positions'])
 bx=np.array([atom.coord for res in q['D'] for atom in res if atom.element not in ['H','D']])
 tx=np.array([atom.coord for ch in q if ch.id!='D' for res in ch for atom in res if atom.element not in ['H','D']])
 distances=cdist(bx,tx)
 rows.append({'id':x['id'],'sequence_matches':True,'target_sequence_and_backbone_unchanged':True,'noninterface_sequence_unchanged':True,'mutations_only_exposed_residues':True,'max_internal_CA_distance_change_A':maxdist,'minimum_interchain_heavy_distance_A':float(distances.min()),'heavy_atom_pairs_below_1_5_A':int((distances<1.5).sum())})
(r/'design-integrity-audit.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))

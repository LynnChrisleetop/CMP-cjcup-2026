from pathlib import Path
import json,numpy as np,pydssp
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent;b=r.parent;parser=PDBParser(QUIET=True);out=[]
files=[('design','new_beta',Path(json.loads((r/'fold-rescue/selected.json').read_text())[0]['backbone']))]
for parent in [r/'fold-rescue/monomer',b/'af2-beta-rescue-v15-20261119',b/'af2-beta-v15-20261119']:
 for p in parent.glob('*/model_*.pdb'):files.append((parent.name,p.parent.name,p))
for group,sid,p in files:
 st=parser.get_structure('s',str(p))[0]
 chains=[c for c in st if len([x for x in c if 'CA' in x])==80]
 if not chains:continue
 residues=[x for x in chains[0] if all(k in x for k in ['N','CA','C','O'])]
 if len(residues)!=80:continue
 xyz=np.array([[x[k].coord for k in ['N','CA','C','O']] for x in residues])
 ss=pydssp.assign(xyz,out_type='c3');s=''.join(ss.tolist())
 out.append({'group':group,'id':sid,'file':str(p),'secondary_structure':s,'helix':s.count('H'),'beta':s.count('E'),'coil':s.count('-')})
(r/'secondary-structure-review.json').write_text(json.dumps(out,indent=2))
for x in out:
 if x['group']=='design' or (x['group'].startswith('af2-beta-rescue')):print(x)

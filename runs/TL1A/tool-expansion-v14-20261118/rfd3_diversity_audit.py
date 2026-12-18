
from pathlib import Path
import json
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import pydssp
r=Path(__file__).resolve().parent
sources=json.loads((r.parent/'diversity-v13-20261118/ipsae/source-index.json').read_text())
ref=next(x for x in sources if x['id']=='d20_v12_02' and x['engine']=='OF3' and x['replicate']=='seed42')
def feature(path,binder,offset):
 st=PDBParser(QUIET=True).get_structure('x',str(path))[0];b=st[binder]
 coords=np.array([[res[k].coord for k in ['N','CA','C','O']] for res in b],dtype=np.float32)
 ss=pydssp.assign(coords,out_type='c3')
 heavy=np.array([x.coord for x in b.get_atoms() if x.element not in ['H','D']])
 ep=set()
 for c in st:
  if c.id==binder:continue
  for i,res in enumerate(c,1):
   t=np.array([x.coord for x in res.get_atoms() if x.element not in ['H','D']])
   if cdist(heavy,t).min()<5:ep.add(i+offset)
 return coords[:,1],''.join(ss),ep
def rmsd(x,y):
 xc=x-x.mean(0);yc=y-y.mean(0);u,s,vt=np.linalg.svd(xc.T@yc);d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt)
 return float(np.sqrt(np.mean(np.sum((xc@u@d@vt-yc)**2,axis=1))))
refca,refss,refep=feature(Path(ref['folder'])/'model.pdb',ref['binder'],71)
rows=[];eps=[]
for p in sorted((r/'rfd3-solmpnn').glob('*/input.pdb')):
 ca,ss,ep=feature(p,'D',87)
 j=len(ep&refep)/len(ep|refep) if ep|refep else 0
 rows.append({'backbone':p.parent.name,'DSSP_c3':ss,'helix_residues':ss.count('H'),'strand_residues':ss.count('E'),'binder_CA_RMSD_to_main_OF3_seed42_no_sequence_alignment':rmsd(ca,refca),'target_contact_UniProt_positions_5A':sorted(ep),'main_contact_Jaccard_chain_collapsed':j,'shared_positions':sorted(ep&refep),'caution':'one generated backbone and one reference pose; target copies collapsed by equivalent UniProt position; side chains will change after sequence design'})
 eps.append(ep)
result={'reference':ref,'reference_DSSP_c3':refss,'reference_contact_positions':sorted(refep),'backbones':rows,'new_backbone_contact_Jaccard':len(eps[0]&eps[1])/len(eps[0]|eps[1]) if len(eps)==2 and eps[0]|eps[1] else None}
(r/'rfd3-diversity-audit.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))

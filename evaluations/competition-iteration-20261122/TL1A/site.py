from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
prev=r.parents[1]/'competition-panel-20261122/TL1A'
p=PDBParser(QUIET=True)
out=[]
for seed in (46,47):
 m=p.get_structure('x',prev/f'alt80-N133/expanded-seed{seed}-N133-glycans.pdb')[0]
 binder=list(m['D']);target=[a.coord for c in 'ABC' for a in m[c].get_atoms() if a.element!='H']
 sugars=[a.coord for c in 'GHI' for a in m[c].get_atoms() if a.element!='H']
 for c in 'GHI':m.detach_child(c)
 ShrakeRupley().compute(m,level='R')
 v=[]
 for j,z in enumerate(binder,1):
  a=[q.coord for q in z if q.element!='H']
  v.append(dict(pos=j,aa=seq1(z.resname),target=float(cdist(a,target).min()),gly=float(cdist(a,sugars).min()),sasa=float(z.sasa)))
 out.append(v)
(r/'site-metrics.json').write_text(json.dumps(out,indent=2))
for a,b in zip(*out):
 if min(a['gly'],b['gly'])<11 or min(a['sasa'],b['sasa'])>50 and a['aa'] in 'VILFMWY':
  print(a['pos'],a['aa'],round(min(a['gly'],b['gly']),1),round(min(a['target'],b['target']),1),round(min(a['sasa'],b['sasa']),1))

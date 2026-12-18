
import csv,json,numpy as np,itertools,sys
from pathlib import Path
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
p=Path(sys.argv[1]);e=p/'evaluations';w=Path(__file__).parent
tab=[]
for sid in ('d20_v12_02','d20_v12_07'):
 for seed in (46,47):
  d=e/f'competition-panel-20261122/TL1A/seed{seed}'/sid
  f=d/'confidence-native.npz';m=np.load(f)['pae_angstrom'] if f.exists() else np.asarray(json.loads((d/'confidence.json').read_text())['pae'])
  obj=PDBParser(QUIET=True).get_structure(sid,d/'model.pdb')[0]
  assert [len(obj[c]) for c in 'ABC']==[180]*3 and sum(len(x) for x in obj)==len(m)
  for i,c in enumerate('ABC'):
   a=m[180*i:180*(i+1),540:];b=m[540:,180*i:180*(i+1)].T
   dist=cdist([x['CA'].coord for x in obj[c]],[x['CA'].coord for x in obj['D']])
   tab.append(dict(candidate=sid,seed=seed,chain=c,target_to_binder_min=float(a.min()),binder_to_target_min=float(b.min()),target_to_binder_lt10=int((a<10).sum()),binder_to_target_lt10=int((b<10).sum()),CA_contacts_lt8=int((dist<8).sum()),nearest_CA=float(dist.min())))
with (w/'v12-diagnostics.tsv').open('w',newline='') as f:
 out=csv.DictWriter(f,tab[0],delimiter='\t');out.writeheader();out.writerows(tab)
for r in tab:print(r)

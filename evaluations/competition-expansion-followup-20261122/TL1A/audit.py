import itertools,json,subprocess,sys,os
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[2]
t=p/'runs/TL1A'
old=p/'evaluations/competition-expansion-20261122/TL1A'
panel=p/'evaluations/competition-panel-20261122/TL1A'
rd=lambda x:json.loads(x.read_text())
src=(t/'esmfold2-alt80-review-20261121/review_poses.py').read_text()
head=src[src.index('parser=PDBParser'):src.index('ref,refca')]
tail=src[src.index('def compare'):src.index('controls=')].replace('refca=refca,refcontacts=refcontacts','refca,refcontacts')
ns=dict(PDBParser=PDBParser,np=np,itertools=itertools,cdist=cdist,json=json)
exec(head+tail,ns)
seqs=rd(old/'inputs/sequences.json')
seqs['alt80_R60K_L78Q']=rd(p/'evaluations/competition-iteration-20261122/TL1A/inputs/sequences.json')['alt80_R60K_L78Q']
parent=seqs['alt80_design_3_0'] if 'alt80_design_3_0' in seqs else rd(panel/'inputs/sequences.json')['alt80_design_3_0']
def props(seq):
 a=ProteinAnalysis(seq)
 return dict(GRAVY=a.gravy(),instability_proxy=a.instability_index(),charge_7_4=a.charge_at_pH(7.4),cys=seq.count('C'))
rows=[]
for sid in ('alt80_L78Q','alt80_R60K','alt80_L78N','alt80_R60K_L78Q'):
 z=[]
 for seed in (46,47):
  if sid.endswith('_L78Q') and sid.startswith('alt80_R60K'):
   folder=p/'evaluations/competition-iteration-20261122/TL1A'
  else:floor=old;folder=r if sid=='alt80_L78N' and seed==47 else floor
  f=folder/f'seed{seed}'/sid
  if not (f/'result.json').exists():continue
  a,xyz,cc=ns['read'](f)
  ref,xyz0,c0=ns['read'](panel/f'seed{seed}/alt80_design_3_0')
  _,pose,j=ns['compare'](xyz,cc,xyz0,c0)
  z.append(dict(seed=seed,ipSAE10=a['ipSAE']['10'],parent_ipSAE10=ref['ipSAE']['10'],pose_A=pose,jaccard=j,contact_PAE=a['contact_PAE_median_A'],hard_overlap=a['clash_pairs_below_1_5A']))
  if len(z)==1: first=f
  else:second=f
 if len(z)==2:
  d=r/'N133'/sid;d.mkdir(parents=True,exist_ok=True)
  g=t/'alt80-n133-glycan-20261121'
  for k in ('4BYH','3SGK','5FJI','6ZR4'):
   dest=d/(k+'.pdb')
   if not dest.exists():dest.symlink_to(g/(k+'.pdb'))
  s=(g/'graft-expanded.py').read_text().replace('[42,43,44,45]','[46,47]')
  a=s.index('    source=');f=s.index('\n',a)
  s=s[:a]+"    source=Path({46:"+repr(str(first/'model.pdb'))+",47:"+repr(str(second/'model.pdb'))+"}[seed])"+s[f:]
  s=s.replace('if chain==("A" if seed==42 else "C"):','if chain==min("ABC",key=lambda c:float(np.linalg.norm(bc-list(model[c])[61]["ND2"].coord,axis=1).min())):')
  (d/'graft.py').write_text(s)
  if not all((d/f'expanded-seed{k}-joint.json').exists() for k in (46,47)):
   with (d/'graft.log').open('w') as f:subprocess.run([sys.executable,str(d/'graft.py')],check=True,stdout=f,stderr=subprocess.STDOUT)
  for x in z:
   g=rd(d/f"expanded-seed{x['seed']}-joint.json")['representatives']
   x['glycan_clear']=all(y['target_clashes']==y['binder_clashes']==0 for y in g.values())
   x['glycan_min_A']=min(y['nearest_binder_A'] for y in g.values())
 rows.append(dict(id=sid,properties=props(seqs[sid]),results=z))
(r/'audit.json').write_text(json.dumps(dict(parent_properties=props(parent),rows=rows),indent=2))
print(json.dumps(rows))

from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[1]
t=p/'runs/TL1A'
i=p/'runs/IL7RA'
scope={}
src=(t/'esmfold2-alt80-review-20261121/review_poses.py').read_text()
head=src[src.index('parser=PDBParser'):src.index('ref,refca')]
tail=src[src.index('def compare'):src.index('controls=')].replace('refca=refca,refcontacts=refcontacts','refca,refcontacts')
scope.update(PDBParser=PDBParser,cdist=cdist,np=np,itertools=itertools,json=json)
exec(head+tail,scope)
out=[]
for sid in json.loads((r/'TL1A/ids.json').read_text()):
 base=t/'esmfold2-calibration-20261120/predictions'/sid
 ref,ca,cc=scope['read'](base)
 historical=[dict(seed=42,ipSAE10=ref['ipSAE']['10'])]
 for seed in (43,44,45):
  d=t/'esmfold2-alt80-review-20261121'/f'seed{seed}'/sid/'result.json'
  if d.exists():historical.append(dict(seed=seed,ipSAE10=json.loads(d.read_text())['ipSAE']['10']))
 for seed in (46,47):
  d=r/'TL1A'/f'seed{seed}'/sid
  if not (d/'result.json').exists():continue
  x,a,c=scope['read'](d)
  _,pose,j=scope['compare'](a,c,ca,cc)
  out.append(dict(track='TL1A',id=sid,seed=seed,pose_vs_prior_seed42_A=pose,contact_jaccard=j,contact_PAE_median_A=x['contact_PAE_median_A'],clashes=x['clash_pairs_below_1_5A'],minimum_glycosite_ND2_A=x['minimum_glycosite_ND2_A'],historical=historical))
src=(i/'shared-face03-seed-audit-20261122/diagnose.py').read_text()
src=src.replace("i=r.parent","i=Path("+repr(str(i))+")").replace("range(42,50)","(46,47)")
local={'__file__':str(r/'IL7RA/diagnose-panel.py')}
exec(src,local)
a=json.loads((r/'IL7RA/diagnostics.json').read_text())
for x in a['rows']:
 out.append(dict(track='IL7RA',id='shared_face_03',seed=x['seed'],consensus=x['consensus_pairs_matched'],contact_pae_A=x['contact_PAE_A'],contact_jaccard=x['max_pair_jaccard']))
(r/'pose-summary.json').write_text(json.dumps(out,indent=2))
print(out)

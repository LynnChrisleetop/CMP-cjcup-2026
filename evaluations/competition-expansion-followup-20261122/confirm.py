import os,json,sys,time,subprocess,itertools
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[1]
track=sys.argv[1]
d=r/track
def rd(f):return json.loads(f.read_text())
for _ in range(260):
 if track=='TL1A':
  f=d/'status-46.json'
  if f.exists():
   stage=rd(f)['stage']
   if stage=='complete':break
   if stage=='failed':raise RuntimeError('TL1A first pass failed')
 elif (d/'selected.json').exists():
  if not rd(d/'selected.json') or (d/'first-pass-complete.json').exists():break
  for f in d.glob('fold/*/status.json'):
   if rd(f)['stage']=='failed':raise RuntimeError(str(f))
 time.sleep(15)
else:raise TimeoutError(track)
ids=[]
if track=='TL1A':
 src=(p/'runs/TL1A/esmfold2-alt80-review-20261121/review_poses.py').read_text()
 head=src[src.index('parser=PDBParser'):src.index('ref,refca')]
 tail=src[src.index('def compare'):src.index('controls=')].replace('refca=refca,refcontacts=refcontacts','refca,refcontacts')
 s=dict(PDBParser=PDBParser,np=np,itertools=itertools,cdist=cdist,json=json)
 exec(head+tail,s)
 _,ca,c=s['read'](p/'evaluations/competition-panel-20261122/TL1A/seed46/alt80_design_3_0')
 metrics=[]
 for sid in rd(d/'inputs/sequences.json'):
  x,a,b=s['read'](d/'seed46'/sid)
  _,pose,j=s['compare'](a,b,ca,c)
  eligible=x['ipSAE']['10']>=.50 and pose<=3 and j>=.70 and x['clash_pairs_below_1_5A']==0
  metrics.append(dict(id=sid,ipSAE10=x['ipSAE']['10'],pose_A=pose,contact_jaccard=j,eligible=eligible))
 ids=[(d,x['id']) for x in sorted(metrics,key=lambda x:-x['ipSAE10']) if x['eligible']][:2]
else:
 metrics=[]
 for x in rd(d/'selected.json'):
  sid=x['id'];f=d/'fold'/sid/'seed46'/sid/'result.json'
  score=rd(f)['ipSAE']['10']
  metrics.append(dict(id=sid,ipSAE10=score,eligible=score>=.20))
 ids=[(d/'fold'/x['id'],x['id']) for x in sorted(metrics,key=lambda x:-x['ipSAE10']) if x['eligible']][:2]
(d/'first-pass-metrics.json').write_text(json.dumps(metrics,indent=2))
(d/'confirmation-selection.json').write_text(json.dumps([sid for _,sid in ids]))
w=p/'runs/TL1A/esmfold2-calibration-20261120'
py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
for q,sid in ids:
 with (q/f'{sid}-confirm.log').open('w') as l:
  subprocess.run([py,'-u',str(q/'predict.py'),str(w/'weights-xet'),sid],cwd=q,stdout=l,stderr=subprocess.STDOUT,check=True,
   env=dict(os.environ,CUDA_VISIBLE_DEVICES='0' if track=='TL1A' else '1',PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4',ESM_SEED='47',ESM_STATUS_FILE=f'{sid}-confirm-status.json'))
(d/'confirmation-complete.json').write_text(json.dumps({'confirmed':len(ids)}))

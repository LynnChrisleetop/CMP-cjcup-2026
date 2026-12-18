from pathlib import Path
cal=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120')
runtime='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
anchors={'TL1A': ('two-track-symmetry-review-20261125/TL1A/refold', ['tl_prospective_fixed_2', 'tl1a_surface_followup_1', 'tl1a_surface_expansion_5']), 'IL7RA': ('two-track-symmetry-review-20261125/IL7RA/refold', ['il7_long_design_7_1', 'il7ra_surface_followup_1'])}
from pathlib import Path
import csv,json,os,subprocess
w=Path(__file__).parent;e=w.parent
import time
for folder,pidname in [('two-track-surface-expansion-20261125','worker.pid'),('two-track-iteration-watch-20261125','worker.pid'),('tl1a-rfd4-comparison-20261125','rfd4-evaluate.pid')]:
 f=e/folder/pidname
 if not f.exists():continue
 proc=Path('/proc')/f.read_text().strip()/'stat'
 while proc.is_file():
  try:
   if proc.read_text().rsplit(')',1)[1].split()[0]=='Z':break
  except FileNotFoundError:break
  time.sleep(15)

env=dict(os.environ,ESM_SEED='59',ESM_STATUS_FILE='status-59.json',PYTHONPATH=str(cal/'biohub-esm'),OMP_NUM_THREADS='4')
with (w/'seed59-registry.tsv').open('w',newline='') as out:
 t=csv.writer(out,delimiter='\t');t.writerow(['target','candidate','seed','best_pair_min','worst_pair_min','merged_min','source']);out.flush()
 for target,(sub,ids) in anchors.items():
  f=e/sub
  with (w/(target+'-seed59.log')).open('a') as log:
   subprocess.run([runtime,'-u',str(f/'predict.py'),str(cal/'weights-xet'),*ids],cwd=f,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
  for cid in ids:
   d=f/'seed59'/cid
   import numpy as np
   m=np.load(d/'confidence-native.npz')['pae_angstrom']
   n,k=(180,3) if target=='TL1A' else (219,1);i=n*k
   def s(a):
    mask=a<10;cnt=mask.sum(1);d0=np.maximum(1,1.24*np.cbrt(np.maximum(cnt,19)-15)-1.8)
    return float(((mask/(1+(a/d0[:,None])**2)).sum(1)/np.maximum(cnt,1)).max())
   q=[min(s(m[j:j+n,i:]),s(m[i:,j:j+n])) for j in range(0,i,n)]
   t.writerow([target,cid,59,max(q),min(q),min(s(m[:i,i:]),s(m[i:,:i])),str(d/'result.json')]);out.flush()
(w/'COMPLETE').touch()

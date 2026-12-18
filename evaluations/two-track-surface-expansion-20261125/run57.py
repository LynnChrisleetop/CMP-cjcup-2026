from pathlib import Path
cal=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120')
runtime='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
import csv,json,os,subprocess,time
w=Path(__file__).resolve().parent
e=w.parent
p=e.parent
def wait(pidfile):
 pid=int(pidfile.read_text())
 while True:
  try:
   if (Path('/proc')/str(pid)/'stat').read_text().rsplit(')',1)[1].split()[0]=='Z':break
  except FileNotFoundError:break
  time.sleep(10)
for target in ('TL1A','IL7RA'):wait(w/target/'worker.pid')
subprocess.run(['python3',str(w/'select.py')],cwd=p,check=True)
plans=json.loads((w/'candidate-panel.json').read_text())
anchors={k:(w.name+'/'+k+'/refold',v['panel']) for k,v in plans.items() if v['selected']}
wait(e/'two-track-surface-followup-20261125/refold56.pid')
wait(e/'tl1a-rfd4-comparison-20261125/rfd4-evaluate.pid')
env=dict(os.environ,ESM_SEED='57',ESM_STATUS_FILE='status-57.json',PYTHONPATH=str(cal/'biohub-esm'),OMP_NUM_THREADS='4')
with (w/'seed57-registry.tsv').open('w',newline='') as out:
 t=csv.writer(out,delimiter='\t');t.writerow(['target','candidate','seed','best_pair_min','worst_pair_min','merged_min','source']);out.flush()
 for target,(sub,ids) in anchors.items():
  f=e/sub
  with (w/(target+'-seed57.log')).open('a') as log:
   subprocess.run([runtime,'-u',str(f/'predict.py'),str(cal/'weights-xet'),*ids],cwd=f,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
  for cid in ids:
   d=f/'seed57'/cid
   import numpy as np
   m=np.load(d/'confidence-native.npz')['pae_angstrom']
   n,k=(180,3) if target=='TL1A' else (219,1);i=n*k
   def s(a):
    mask=a<10;cnt=mask.sum(1);d0=np.maximum(1,1.24*np.cbrt(np.maximum(cnt,19)-15)-1.8)
    return float(((mask/(1+(a/d0[:,None])**2)).sum(1)/np.maximum(cnt,1)).max())
   q=[min(s(m[j:j+n,i:]),s(m[i:,j:j+n])) for j in range(0,i,n)]
   t.writerow([target,cid,57,max(q),min(q),min(s(m[:i,i:]),s(m[i:,:i])),str(d/'result.json')]);out.flush()
(w/'COMPLETE').touch()

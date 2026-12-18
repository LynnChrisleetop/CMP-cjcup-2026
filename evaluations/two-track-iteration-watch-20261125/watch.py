from pathlib import Path
import csv,json,time,subprocess,os
from Bio.PDB import PDBParser
import numpy as np
e=Path(__file__).resolve().parents[1]
w=Path(__file__).resolve().parent
waves={56:e/'two-track-surface-followup-20261125',57:e/'two-track-surface-expansion-20261125'}
def wait(folder,seed):
 pid=folder/('refold56.pid' if seed==56 else 'worker.pid')
 while not (folder/'COMPLETE').exists():
  try:
   stat=(Path('/proc')/pid.read_text().strip()/'stat').read_text().rsplit(')',1)[1].split()[0]
   if stat=='Z':return False
  except FileNotFoundError:return False
  time.sleep(20)
 return True
def pose(a,b):
 from itertools import permutations
 parser=PDBParser(QUIET=True)
 def ca(p):
  m=parser.get_structure('p',p)[0]
  return {c.id:np.array([z['CA'].coord for z in c]) for c in m}
 a,b=ca(a),ca(b);names=sorted(set(a)-{'D'})
 x=np.concatenate([b[c] for c in names]); opts=[]
 for perm in permutations(names):
  y=np.concatenate([a[c] for c in perm])
  u,_,v=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)));r=u@np.diag([1,1,np.linalg.det(u@v)])@v
  f=lambda v:(v-x.mean(0))@r+y.mean(0)
  opts.append((np.sqrt(((f(x)-y)**2).sum(1).mean()),np.sqrt(((f(b['D'])-a['D'])**2).sum(1).mean())))
 low=min(x[0] for x in opts)
 return float(min(y for x,y in opts if x<=low+.25))
results=[]
for seed,d in waves.items():
 if not wait(d,seed):
  print('wave incompletely exited',seed,flush=True);continue
 by=list(csv.DictReader((d/f'seed{seed}-registry.tsv').open(),delimiter='\t'))
 if not by:continue
 panel=json.loads((d/'candidate-panel.json').read_text())
 for t,m in panel.items():
  sub={r['candidate']:r for r in by if r['target']==t}
  if m['parent'] not in sub:continue
  b=sub[m['parent']]
  for cid,x in sub.items():
   if cid==m['parent']:continue
   delta=float(x['best_pair_min'])-float(b['best_pair_min'])
   rms=pose(Path(b['source']).with_name('model.pdb'),Path(x['source']).with_name('model.pdb'))
   results.append(dict(target=t,seed=seed,candidate=cid,score=float(x['best_pair_min']),gain=delta,pose_RMSD_A=rms,advance=delta>=.02 and rms<=3,source=x['source']))
 (w/'decision-registry.json').write_text(json.dumps(results,indent=2))
 print('wave evaluated',seed,len(results),flush=True)
cal=e.parent/'runs/TL1A/esmfold2-calibration-20261120'
import shutil,sys
for t in ('TL1A','IL7RA'):
 chosen=sorted((r for r in results if r['target']==t and r['advance']),key=lambda r:-r['gain'])[:2]
 if not chosen:continue
 d=w/t;d.mkdir(exist_ok=True)
 src=waves[chosen[0]['seed']]/t/'refold'
 shutil.copy2(src/'predict.py',d/'predict.py')
 shutil.copytree(src/'inputs',d/'inputs',dirs_exist_ok=True)
 parent=json.loads((waves[chosen[0]['seed']]/'candidate-panel.json').read_text())[t]['parent']
 pack={parent:json.loads((src/'inputs/sequences.json').read_text())[parent]}
 for r in chosen:
  f=waves[r['seed']]/t/'refold/inputs/sequences.json'
  pack[r['candidate']]=json.loads(f.read_text())[r['candidate']]
 (d/'inputs/sequences.json').write_text(json.dumps(pack,indent=2))
 with (d/'seed58.log').open('w') as log:
  subprocess.run([sys.executable,'-u',str(d/'predict.py'),str(cal/'weights-xet')],cwd=d,env=dict(os.environ,ESM_SEED='58',PYTHONPATH=str(cal/'biohub-esm'),OMP_NUM_THREADS='4'),stdout=log,stderr=subprocess.STDOUT,check=True)
 final=[]
 for cid in pack:
  root=d/'seed58'/cid
  a={}
  for line in (root/'model_10_10.txt').read_text().splitlines():
   z=line.split()
   if len(z)>6 and z[4]=='asym' and 'D' in z[:2]:a[tuple(z[:2])]=float(z[5])
  q=[min(a[c,'D'],a['D',c]) for c in ('ABC' if t=='TL1A' else 'A')]
  final.append(dict(id=cid,seed=58,best_pair_min=max(q),worst_pair_min=min(q)))
 (d/'seed58-summary.json').write_text(json.dumps(final,indent=2))
(w/'COMPLETE').touch()

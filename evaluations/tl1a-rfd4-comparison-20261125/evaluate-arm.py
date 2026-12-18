import csv,json,os,subprocess,sys,time
from pathlib import Path
import numpy as np
w=Path(__file__).resolve().parent;p=w.parents[1]
mode=sys.argv[1];d=w/(mode+'_arm')
py=sys.executable
native='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/modern-reuse-env/bin/python'
cal=p/'runs/TL1A/esmfold2-calibration-20261120'
def read(f):return json.loads(f.read_text())
def run(args,log,**kw):
 with log.open('a') as f:subprocess.run(args,cwd=w,stdout=f,stderr=subprocess.STDOUT,check=True,**kw)
def wait(pid):
 while True:
  a=Path('/proc')/str(pid)/'stat'
  try:
   if a.read_text().rsplit(')',1)[1].split()[0]=='Z':break
  except FileNotFoundError:break
  time.sleep(10)
def score(x):
 v=x<10;n=v.sum(1);d=np.maximum(1,1.24*np.cbrt(np.maximum(n,19)-15)-1.8)
 return float(((v/(1+(x/d[:,None])**2)).sum(1)/np.maximum(n,1)).max())
if mode=='rfd4':
 wait(int((w/'rfd4-generation.pid').read_text()))
 assert (w/'RFD4_GENERATION_OK').exists(), 'RFD4 generation unavailable'
 norm=w/'rfd4-normalized';norm.mkdir(exist_ok=True)
 files=sorted((w/'rfd4-design/inference_samples').rglob('*_generated.cif'))
 assert files,'No native RFD4 complexes'
 for j,f in enumerate(files):(norm/f'altpatch_rfd4_{j}.cif').write_bytes(f.read_bytes())
 run([native,'-u',str(w/'integrate-rfd4.py')],w/'rfd4-screen-worker.log')
else:wait(int((w/'rfd3-screen.pid').read_text()))
status=read(d/'screen-status.json')
assert status['stage'] in ('complete','nominees_ready'),status
nom=d/'nominees.json'
rows=read(nom) if nom.exists() else []
ids=[x['id'] for x in rows]
assert len(ids)<=2
out=[]
for seed in (46,54):
 if not ids:break
 env=dict(os.environ,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json',PYTHONPATH=str(cal/'biohub-esm'),OMP_NUM_THREADS='4')
 run([py,'-u',str(d/'ESM/predict.py'),str(cal/'weights-xet'),*ids],d/f'ESM-{seed}.log',env=env)
 for cid in ids:
  f=d/'ESM'/f'seed{seed}'/cid/'confidence-native.npz';m=np.load(f)['pae_angstrom']
  pair=[min(score(m[i:i+180,540:]),score(m[540:,i:i+180])) for i in (0,180,360)]
  out.append(dict(arm=mode,candidate_id=cid,seed=seed,best_pair_min=max(pair),worst_pair_min=min(pair),merged_min=min(score(m[:540,540:]),score(m[540:,:540])),A_pair_min=pair[0],B_pair_min=pair[1],C_pair_min=pair[2],result_path=str(f.with_name('result.json').relative_to(p))))
f=w/(mode+'-registry.tsv')
with f.open('w',newline='') as t:
 fields=['arm','candidate_id','seed','best_pair_min','worst_pair_min','merged_min','A_pair_min','B_pair_min','C_pair_min','result_path']
 a=csv.DictWriter(t,fields,delimiter='\t');a.writeheader();a.writerows(out)
(w/(mode+'-comparison-status.json')).write_text(json.dumps(dict(stage='complete',nominees=len(ids),evaluations=len(out)),indent=2))

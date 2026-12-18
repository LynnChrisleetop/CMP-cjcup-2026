import json,os,re,sys,time,subprocess,itertools
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser,PDBParser
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[1]
d=r/sys.argv[1];e=d/'ESM';arm=json.loads((d/'arm.json').read_text());L=arm['length']
def read(f):return json.loads(f.read_text())
def state(s,**k):(d/'screen-status.json').write_text(json.dumps(dict(stage=s,**k),indent=2))
def distances(a,b):return cdist([x.coord for x in a],[x.coord for x in b])
def heavy(c):return [x for x in c.get_atoms() if x.element not in ('H','D')]
def geometry(path):
 m=PDBParser(QUIET=True).get_structure('p',path)[0]
 assert [len(m[c]) for c in 'ABCD']==[180,180,180,L]
 cs=[np.array([z['CA'].coord for z in m[k]]) for k in 'ABCD']
 ba=heavy(m['D']);c=set();clash=0
 binder_positions={z.id:j for j,z in enumerate(m['D'],1)}
 for k,cid in enumerate('ABC'):
  ta=heavy(m[cid]);positions={z.id:j for j,z in enumerate(m[cid],72)}
  ds=distances(ta,ba);clash+=int((ds<1.5).sum())
  c.update((k,positions[ta[x].parent.id],binder_positions[ba[y].parent.id]) for x,y in zip(*np.where(ds<=5)))
 return cs,c,clash
source=(p/'runs/TL1A/esmfold2-alt80-review-20261121/review_poses.py').read_text()
start=source.index('def fit');end=source.index('controls=')
s=source[start:end]
s=s[:s.index('ref,refca')]+s[s.index('def compare'):]
s=s.replace('refca=refca,refcontacts=refcontacts','refca,refcontacts')
ns=dict(np=np,itertools=itertools)
exec(s,ns)
try:
 state('waiting_generation')
 for _ in range(180):
  f=d/'status.json'
  if f.exists():
   s=read(f)['stage']
   if s=='complete':break
   if s=='failed':raise RuntimeError('generation failed')
  time.sleep(5)
 else:raise TimeoutError('generation')
 table=[]
 for f in sorted((d/'outputs/intermediate_designs_inverse_folded').glob('*.cif')):
  m=MMCIFParser(QUIET=True).get_structure(f.stem,f)[0]
  if 'D' in m and len(m['D'])==L:b=m['D']
  else:b=next(c for c in m if len(c)==L)
  seq=''.join(seq1(z.resname) for z in b if 'CA' in z)
  assert len(seq)==L and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
  target=[a for c in m if c is not b for a in heavy(c)]
  x=distances(target,heavy(b));clash=int((x<1.5).sum())
  contacts=int((x<=5).sum())
  table.append(dict(id='tl_ind_'+d.name+'_'+f.stem,sequence=seq,source=str(f),backbone=f.stem.rsplit('_',1)[0],clashes=clash,contacts=contacts,prelim=bool(clash==0 and contacts>0 and 'C' not in seq and not re.search('N[^P][ST]',seq))))
 assert len(table)==8,len(table)
 (d/'generated.json').write_text(json.dumps(table,indent=2))
 eligible={}
 for x in sorted(table,key=lambda x:-x['contacts']):
  if x['prelim'] and x['sequence'] not in {y['sequence'] for y in eligible.values()}:
   eligible.setdefault(x['backbone'],x)
 pool=list(eligible.values())[:2]
 (d/'selected.json').write_text(json.dumps(pool,indent=2))
 if not pool:state('complete',candidates=0);raise SystemExit(0)
 (e/'inputs/sequences.json').write_text(json.dumps({x['id']:x['sequence'] for x in pool},indent=2))
 w=p/'runs/TL1A/esmfold2-calibration-20261120'
 py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
 def predict(seed,ids):
  state('scoring',seed=seed,candidates=ids)
  with (d/f'ESM-{seed}.log').open('w') as f:
   subprocess.run([py,'-u',str(e/'predict.py'),str(w/'weights-xet'),*ids],stdout=f,stderr=subprocess.STDOUT,check=True,
    env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(arm['gpu']),PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4',ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))
 predict(46,[x['id'] for x in pool])
 def get(s,id):return e/f'seed{s}'/id
 rank=[]
 for x in pool:
  sid=x['id'];a=read(get(46,sid)/'result.json')['ipSAE']['10']
  rank.append(dict(id=sid,seed46=a))
 (d/'first-pass.json').write_text(json.dumps(rank,indent=2))
 passing=[x['id'] for x in rank if x['seed46']>=.50 and geometry(get(46,x['id'])/'model.pdb')[2]==0]
 if passing:predict(47,passing)
 passed=[]
 for x in rank:
  sid=x['id']
  if sid not in passing:continue
  f,g=[get(s,sid) for s in (46,47)]
  a,ac,h=geometry(f/'model.pdb');b,bc,j=geometry(g/'model.pdb')
  _,pose,overlap=ns['compare'](b,bc,a,ac)
  x.update(seed47=read(g/'result.json')['ipSAE']['10'],pose_A=pose,contact_jaccard=overlap)
  x['passed']=x['seed47']>=.50 and pose<=3 and overlap>=.60 and h+j==0
  if not x['passed']:continue
  gdir=d/'N133'/sid;gdir.mkdir(parents=True,exist_ok=True)
  src=p/'runs/TL1A/alt80-n133-glycan-20261121'
  for k in ('4BYH','3SGK','5FJI','6ZR4'):
   z=gdir/(k+'.pdb')
   if not z.exists():z.symlink_to(src/(k+'.pdb'))
  s=(src/'graft-expanded.py').read_text().replace('[42,43,44,45]','[46,47]')
  lo=s.index('    source=');hi=s.index('\n',lo)
  s=s[:lo]+"    source=Path("+repr({46:str(f/'model.pdb'),47:str(g/'model.pdb')})+"[seed])"+s[hi:]
  s=s.replace('if chain==("A" if seed==42 else "C"):','if chain==min("ABC",key=lambda c:float(np.linalg.norm(bc-list(model[c])[61]["ND2"].coord,axis=1).min())):')
  (gdir/'graft.py').write_text(s)
  with (gdir/'graft.log').open('w') as log:subprocess.run([sys.executable,str(gdir/'graft.py')],stdout=log,stderr=subprocess.STDOUT,check=True)
  gly=[]
  for k in (46,47):
   z=read(gdir/f'expanded-seed{k}-joint.json')['representatives']
   gly.append(dict(seed=k,clear=all(a['target_clashes']==a['binder_clashes']==0 for a in z.values()),distance_A=min(a['nearest_binder_A'] for a in z.values())))
  y=ProteinAnalysis(next(y['sequence'] for y in pool if y['id']==sid))
  x.update(N133=gly,developability=dict(GRAVY=y.gravy(),instability_proxy=y.instability_index(),charge_pH7_4=y.charge_at_pH(7.4)))
  passed.append(sid)
 (d/'decisions.json').write_text(json.dumps(rank,indent=2))
 state('complete',candidates=len(pool),passed=passed)
except Exception as exc:
 state('failed',error=str(exc))
 raise

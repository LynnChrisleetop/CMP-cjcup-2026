import json,os,re,sys,time,subprocess,itertools
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser,PDBParser,PDBIO
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;p=r.parents[1]
d=r/sys.argv[1];e=d/'ESM';arm=json.loads((d/'arm.json').read_text())
def rd(f):return json.loads(f.read_text())
def state(s,**k):
 t=d/'screen-status.tmp';t.write_text(json.dumps(dict(stage=s,**k),indent=2));t.replace(d/'screen-status.json')
parser=PDBParser(QUIET=True);cif=MMCIFParser(QUIET=True)
ref=parser.get_structure('ref',r/'reference.pdb')[0]
motif=np.array(arm['motif'])-1
common={tuple(x) for x in rd(r/'anchor-consensus.json')['common_contact_pairs'] if x[2]-1 in motif}
def heavy(c):return [(j,a.coord) for j,z in enumerate(c,1) for a in z if a.element not in ('H','D')]
def ca(c):return np.array([z['CA'].coord for z in c])
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((x-a).T@(y-b));d=np.eye(3);d[2,2]=np.linalg.det(u@v);rot=u@d@v;return rot,b-a@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
def compare(t,b,tref,bref,indices):
 x=np.concatenate([ca(c) for c in t]);opts=[]
 for order in itertools.permutations(range(3)):
  y=np.concatenate([ca(tref[j]) for j in order]);a,k=fit(x,y)
  ix=np.argsort(np.linalg.norm(x@a+k-y,axis=1))[:int(len(x)*.8)];a,k=fit(x[ix],y[ix])
  opts.append((rms(x[ix]@a+k,y[ix]),rms(ca(b)[indices]@a+k,ca(bref)[indices]),order,a,k))
 low=min(z[0] for z in opts)
 return min((z for z in opts if z[0]<=low+.25),key=lambda z:z[1])
def pairs(t,b,perm,backbone_only=False):
 a=([(j,a.coord) for j,z in enumerate(b,1) for a in z if a.name in ('N','CA','C','O')] if backbone_only else heavy(b));out=set();clashes=0
 for j,c in enumerate(t):
  q=heavy(c);x=cdist([k[1] for k in q],[k[1] for k in a])
  out.update(('ABC'[perm[j]],q[u][0]+71,a[v][0]) for u,v in zip(*np.where(x<=5.)))
  clashes+=int((x<1.5).sum())
 return out,clashes
def split(model):
 z=list(model);b=next(q for q in z if len(q)==80);t=[q for q in z if q is not b]
 assert len(t)==3 and all(len(x)==180 for x in t)
 return t,b
rt=[ref[c] for c in 'ABC'];rb=ref['D'];rs=''.join(seq1(z.resname) for z in rb)
patches={k:set(x['uniprot']) for k,x in rd(r/'protocol.json')['target_patches'].items()}
def face_for(name):
 return next(face for face in patches if face in name)
def eval_motif(f):
 obj=parser.get_structure('x',f)[0];t,b=split(obj)
 sid=f.parent.name
 proposal=next(x for x in eligible if x['id']==sid)
 tt,bb=split(cif.get_structure('design',proposal['source'])[0])
 _,pose,order,_,_=compare(t,b,tt,bb,np.arange(80))
 con,h=pairs(t,b,order)
 design,_=pairs(tt,bb,(0,1,2),backbone_only=True)
 patch={i for _,i,_ in con if i in patches[face_for(sid)]}
 return dict(anchor_RMSD_A=pose,anchor_contact_recovery=len(design&con)/max(1,len(design)),hard_overlap=h,patch_contacts=len(patch),N133_ND2_min_A=float(cdist([x[1] for x in heavy(b)],[list(c)[61]['ND2'].coord for c in t]).min()))

try:
 state('waiting_generation')
 for _ in range(300):
  f=d/'status.json'
  if f.exists():
   s=rd(f)['stage']
   if s=='complete':break
   if s=='failed':raise RuntimeError('PXDesign generation failed')
  time.sleep(5)
 else:raise TimeoutError('generation')
 rows=[];seen=set()
 geom={}
 for f in sorted((d/'outputs/intermediate_designs_inverse_folded').glob('*.cif')):
  m=cif.get_structure(f.stem,f)[0];t,b=split(m)
  seq=''.join(seq1(z.resname) for z in b)
  assert len(seq)==80
  con,h=pairs(t,b,(0,1,2),backbone_only=True)
  face=face_for(f.stem)
  patch=len({i for _,i,_ in con if i in patches[face]})
  patch_shape=len({(chain,i) for chain,i,_ in con})>=10
  sid='tl_independent_'+d.name+'_'+f.stem
  stem=f.stem.rsplit('_',1)[0]
  x=ca(b);y=ca(rb);a,k=fit(x,y)
  rm=rms(x@a+k,y)
  duplicate=seq in seen;seen.add(seq)
  numbering=[z.id[1] for z in b]
  residues=list(b)
  maximum_CN=float(max(np.linalg.norm(pre['C'].coord-nxt['N'].coord) for pre,nxt in zip(residues,residues[1:])))
  continuous=numbering==list(range(1,81)) and maximum_CN<=1.8
  valid=not duplicate and 'C' not in seq and not re.search('N[^P][ST]',seq) and h==0 and patch>=1 and patch_shape and rm>=2.0 and continuous
  rows.append(dict(id=sid,face=face,sequence=seq,backbone=stem,source=str(f),patch_contacts=patch,clashes=h,binder_RMSD_to_parent_A=rm,geometry_pass=valid,continuous_backbone=continuous,max_peptide_CN_A=maximum_CN))
  geom[stem]=x
 references={'alt80_R60K':ca(rb)}
 corrected=r.with_name('tl1a-motif-scaffold-single-anchor-20261122')/'single_anchor'
 for f in sorted((corrected/'outputs/intermediate_designs').glob('*.cif')):
  _,chain=split(cif.get_structure(f.stem,f)[0])
  references['single_anchor/'+f.stem]=ca(chain)
 for f in sorted(Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-independent-alternate-helices-20261123/alternate_helices/outputs/intermediate_designs').glob('*.cif')):
  _,chain=split(cif.get_structure(f.stem,f)[0])
  references['alternate_helices/'+f.stem]=ca(chain)
 for f in sorted(Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-new-epitope-20261123/new_epitope/outputs/intermediate_designs').glob('*.cif')):
  _,chain=split(cif.get_structure(f.stem,f)[0])
  references['new_epitope/'+f.stem]=ca(chain)
 diversity={}
 eligible=[]
 for stem in sorted(geom):
  siblings=[x for x in rows if x['backbone']==stem and x['geometry_pass']]
  x=geom[stem]
  distances={}
  for label,y in references.items():
   rotation,translation=fit(x,y)
   distances[label]=rms(x@rotation+translation,y)
  neighbor=min(distances,key=distances.get)
  novel=distances[neighbor]>=2.0
  diversity[stem]=dict(neighbor=neighbor,RMSD_A=distances[neighbor],distinct=novel)
  if not novel:
   for row in rows:
    if row['backbone']==stem:
     row['geometry_pass']=False
  if siblings and novel:
   eligible+=siblings
   references['single_anchor/'+stem]=x
 (d/'diversity.json').write_text(json.dumps(diversity,indent=2))
 (d/'generated.json').write_text(json.dumps(rows,indent=2))
 (d/'selected.json').write_text(json.dumps(eligible,indent=2))
 if not eligible:
  (d/'decisions.json').write_text('[]');state('complete',scaffolds=0,scored=0);raise SystemExit(0)
 (e/'inputs/sequences.json').write_text(json.dumps({x['id']:x['sequence'] for x in eligible},indent=2))
 w=p/'runs/TL1A/esmfold2-calibration-20261120'
 py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
 if eligible:
  state('fold_screen',candidates=[x['id'] for x in eligible])
  with (d/'fold-only.log').open('w') as log:
   subprocess.run([py,'-u',str(e/'fold-only.py'),str(w/'weights-xet')],stdout=log,stderr=subprocess.STDOUT,check=True,
    env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(arm['gpu']),PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4'))
  folds=rd(e/'fold-only/results.json')
  eligible=[x for x in eligible if folds[x['id']]['passed']]
  (d/'fold-selected.json').write_text(json.dumps(eligible,indent=2))
  if not eligible:
   (d/'decisions.json').write_text('[]');state('complete',scored=0,passed=[]);raise SystemExit(0)
 def predict(seed,ids):
  state('scoring',seed=seed,arm=sys.argv[1],candidates=ids)
  with (d/f'ESM-{seed}.log').open('w') as l:
   subprocess.run([py,'-u',str(e/'predict.py'),str(w/'weights-xet'),*ids],stdout=l,stderr=subprocess.STDOUT,check=True,
    env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(arm['gpu']),PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4',ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))
 def run_dir(s,sid):return e/f'seed{s}'/sid
 predict(46,[x['id'] for x in eligible])
 rank=[]
 for x in eligible:
  sid=x['id'];f=run_dir(46,sid)
  sc=rd(f/'result.json')['ipSAE']['10']
  z=eval_motif(f/'model.pdb')
  gate=sc>=.50 and z['anchor_RMSD_A']<=5 and z['anchor_contact_recovery']>=.40 and z['patch_contacts']>=1 and z['hard_overlap']==0
  rank.append(dict(id=sid,seed46=sc,gate46=gate,geometry46=z))
 (d/'first-pass.json').write_text(json.dumps(rank,indent=2))
 advanced=[x['id'] for x in rank if x['gate46']]
 if advanced:predict(47,advanced)
 passed=[]
 for x in rank:
  sid=x['id']
  if sid not in advanced:continue
  f,g=[run_dir(s,sid) for s in (46,47)]
  sc=rd(g/'result.json')['ipSAE']['10'];z=eval_motif(g/'model.pdb')
  ta,a=split(parser.get_structure('a',f/'model.pdb')[0]);tb,b=split(parser.get_structure('b',g/'model.pdb')[0])
  _,pose,perm,_,_=compare(tb,b,ta,a,np.arange(80))
  c1,_=pairs(ta,a,(0,1,2));c2,_=pairs(tb,b,perm)
  j=len(c1&c2)/max(1,len(c1|c2))
  x.update(seed47=sc,seed_pair_pose_A=pose,contact_jaccard=j,geometry47=z)
  x['passed']=sc>=.50 and pose<=3 and j>=.60 and z['hard_overlap']==0 and z['anchor_RMSD_A']<=5 and z['anchor_contact_recovery']>=.40 and z['patch_contacts']>=1
  if not x['passed']:continue
  predict(52,[sid])
  hold=run_dir(52,sid)
  hs=rd(hold/'result.json')['ipSAE']['10']
  ht,hb=split(parser.get_structure('holdout',hold/'model.pdb')[0])
  _,hp,hperm,_,_=compare(ht,hb,ta,a,np.arange(80))
  hc,hh=pairs(ht,hb,hperm)
  hj=len(c1&hc)/max(1,len(c1|hc))
  x.update(seed52=hs,holdout_pose_A=hp,holdout_contact_jaccard=hj)
  x['passed']=hs>=.50 and hp<=3 and hj>=.60 and hh==0
  if not x['passed']:continue
  q=d/'N133'/sid;q.mkdir(parents=True,exist_ok=True)
  lib=p/'runs/TL1A/alt80-n133-glycan-20261121'
  for k in ('4BYH','3SGK','5FJI','6ZR4'):
   u=q/(k+'.pdb')
   if not u.exists():u.symlink_to(lib/(k+'.pdb'))
  code=(lib/'graft-expanded.py').read_text().replace('[42,43,44,45]','[46,47,52]')
  lo=code.index('    source=');hi=code.index('\n',lo)
  code=code[:lo]+"    source=Path("+repr({46:str(f/'model.pdb'),47:str(g/'model.pdb'),52:str(hold/'model.pdb')})+"[seed])"+code[hi:]
  code=code.replace('if chain==("A" if seed==42 else "C"):','if chain==min("ABC",key=lambda c:float(np.linalg.norm(bc-list(model[c])[61]["ND2"].coord,axis=1).min())):')
  (q/'graft.py').write_text(code)
  with (q/'graft.log').open('w') as log:subprocess.run([sys.executable,str(q/'graft.py')],stdout=log,stderr=subprocess.STDOUT,check=True)
  gly=[]
  for seed in (46,47,52):
   u=rd(q/f'expanded-seed{seed}-joint.json')['representatives']
   gly.append(dict(seed=seed,clear=all(v['target_clashes']==v['binder_clashes']==0 for v in u.values()),distance_A=min(v['nearest_binder_A'] for v in u.values())))
  pa=ProteinAnalysis(next(v['sequence'] for v in eligible if v['id']==sid))
  x.update(N133=gly,developability=dict(GRAVY=pa.gravy(),instability_proxy=pa.instability_index(),charge_pH7_4=pa.charge_at_pH(7.4)))
  passed.append(sid)
 (d/'decisions.json').write_text(json.dumps(rank,indent=2))
 state('complete',scaffolds=len({x['backbone'] for x in eligible}),scored=len(eligible),passed=passed)
except Exception as exc:
 state('failed',error=str(exc));raise

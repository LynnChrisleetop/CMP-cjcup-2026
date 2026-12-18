from pathlib import Path
import os,time,subprocess,sys,json,csv,re,hashlib
import numpy as np
from Bio.PDB import MMCIFParser,PDBParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
w=Path(__file__).resolve().parent;e=w.parent;p=e.parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
previous=e/'competition-expansion-followup-20261122/IL7RA/checkpoints'
lead=e/'il7ra-holdout-20261125'
cal=p/'runs/TL1A/esmfold2-calibration-20261120'
def state(stage,**kw):
 t=w/'state.tmp';t.write_text(json.dumps(dict(stage=stage,**kw),indent=2));t.replace(w/'state.json')
def run(name,args,env,timeout=None):
 with (w/(name+'.log')).open('a') as log:
  subprocess.run(args,cwd=w,stdout=log,stderr=subprocess.STDOUT,env=env,check=True,timeout=timeout)
def wait(f):
 if not f.exists():return
 pid=f.read_text().strip();s=Path('/proc')/pid/'stat'
 while True:
  try:
   if s.read_text().rsplit(')',1)[1].split()[0]=='Z':return
  except FileNotFoundError:return
  time.sleep(15)
Boltz=base/'opt/boltzgen-v6-env';cache=base/'cache/boltzgen-v6/models'
uv='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12'
env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4',HF_HUB_OFFLINE='1')
bg=dict(env,PYTHONPATH=str(Boltz/'lib/python3.12/site-packages'))
esm=dict(env,PYTHONPATH=str(cal/'biohub-esm'))
try:
 state('waiting_for_existing_gpu_queue')
 for f in [e/'two-track-symmetry-review-20261125/worker.pid',e/'tl1a-rfd4-comparison-20261125/rfd4-evaluate.pid']:wait(f)
 state('generating',requested=4)
 args=[uv,str(Boltz/'bin/boltzgen'),'run',str(w/'design.yaml'),'--output',str(w/'outputs'),'--protocol','protein-anything','--num_designs','4','--diffusion_batch_size','1','--devices','1','--use_kernels','false','--num_workers','1','--cache',str(cache),'--design_checkpoints',str(previous/'boltzgen1_diverse.ckpt'),'--inverse_fold_checkpoint',str(previous/'boltzgen1_ifold.ckpt'),'--folding_checkpoint',str(previous/'boltz2_conf_final.ckpt'),'--inverse_fold_avoid','C','--inverse_fold_num_sequences','2','--config','design','data.cfg.disulfide_prob=0.0','data.cfg.disulfide_on=false','--steps','design','inverse_folding']
 (w/'generation-command.json').write_text(json.dumps(args))
 run('generation',args,bg,timeout=1200)
 parser=MMCIFParser(QUIET=True); pdb=PDBParser(QUIET=True)
 hs={x[2] for x in json.loads((w/'target-anchor-audit.json').read_text())['max_distance_in_both_seeds_A_logical_full_index_observed_index']}
 known={x['sequence_sha256'] for x in csv.DictReader((p/'registry/candidates.tsv').open(),delimiter='\t')}
 designs=[];seen=set()
 for f in sorted((w/'outputs/intermediate_designs_inverse_folded').glob('*.cif')):
  m=parser.get_structure('d',f)[0];t,b=sorted(m,key=len,reverse=True)
  seq=''.join(seq1(z.resname) for z in b);key=hashlib.sha256(seq.encode()).hexdigest()
  xyz=lambda c:[a.coord for a in c.get_atoms() if a.element!='H']
  dm=cdist(xyz(t),xyz(b));hits={i for i,r in enumerate(t,1) if any(cdist(xyz(r),xyz(b)).ravel()<5)}
  cont=max(float(np.linalg.norm(a['C'].coord-z['N'].coord)) for a,z in zip(b,list(b)[1:]))
  valid=(76<=len(seq)<=88 and set(seq)<=set('ADEFGHIKLMNPQRSTVWY') and not re.search('N[^P][ST]',seq) and dm.min()>=1.5 and cont<=1.8 and len(hits)>=10 and bool(hits&hs) and key not in known and key not in seen)
  seen.add(key)
  designs.append(dict(id='il7_boltz_independent_'+f.stem,sequence=seq,sequence_sha256=key,binder_chain=b.id,target_chain=t.id,source=str(f),backbone=f.stem.rsplit('_',1)[0],hotspot_contacts=len(hits&hs),target_contact_residues=len(hits),hard_clash=int((dm<1.5).sum()),max_CN_A=cont,geometry_pass=bool(valid)))
 (w/'geometry.json').write_text(json.dumps(designs,indent=2));assert designs,'no inverse-folded outputs'
 rows=[x for x in designs if x['geometry_pass']]
 (w/'selected.json').write_text(json.dumps(rows,indent=2))
 if rows:
  state('monomer_screen',candidates=len(rows))
  run('fold-only',[sys.executable,'-u',str(w/'fold-only.py'),str(cal/'weights-xet')],esm)
  folds=json.loads((w/'fold-only/results.json').read_text());rows=[x for x in rows if folds[x['id']]['passed']]
 else:folds={}
 nom=[];used=set()
 for x in sorted(rows,key=lambda x:(-x['hotspot_contacts'],-folds[x['id']]['plddt'],x['id'])):
  if x['backbone'] in used:continue
  nom.append(x);used.add(x['backbone'])
  if len(nom)==2:break
 (w/'nominees.json').write_text(json.dumps(nom,indent=2))
 out=[]
 if nom:
  control='il7_long_design_7_1'
  seq=json.loads((lead/'inputs/sequences.json').read_text())[control]
  (w/'inputs/sequences.json').write_text(json.dumps({control:seq,**{x['id']:x['sequence'] for x in nom}},indent=2))
  specs={x['id']:x for x in nom}
  align=PairwiseAligner(match_score=2,mismatch_score=-4,open_gap_score=-8,extend_gap_score=-1)
  def data(seed,cid):
   f=w/f'seed{seed}'/cid
   m=pdb.get_structure('p',f/'model.pdb')[0]
   a={}
   for line in (f/'model_10_10.txt').read_text().splitlines():
    z=line.split()
    if len(z)>6 and z[4]=='asym' and 'D' in z[:2]:a[tuple(z[:2])]=float(z[5])
   return m,a['A','D'],a['D','A']
  def compare(ref,new,tc,bc):
   abc=lambda c:''.join(seq1(r.resname) for r in c)
   a=list(ref[tc]);b=list(new['A'])
   al=align.align(abc(a),abc(b))[0]
   ij=[(i,j) for (lo,hi),(lo2,hi2) in zip(*al.aligned) for i,j in zip(range(lo,hi),range(lo2,hi2)) if a[i].resname==b[j].resname]
   assert len(ij)>=150
   a1=np.array([a[i]['CA'].coord for i,j in ij]);b1=np.array([b[j]['CA'].coord for i,j in ij])
   ca=lambda c:np.array([r['CA'].coord for r in c])
   x,y=ca(ref[bc]),ca(new['D'])
   u,s,v=np.linalg.svd((b1-b1.mean(0)).T@(a1-a1.mean(0)));r=u@np.diag([1,1,np.linalg.det(u@v)])@v
   pose=float(np.sqrt(np.mean(np.sum(((y-b1.mean(0))@r+a1.mean(0)-x)**2,axis=1))))
   ta=set(zip(*np.where(cdist(a1,x)<8)));tb=set(zip(*np.where(cdist(b1,y)<8)))
   return pose,len(ta&tb)/max(1,len(ta|tb))
  def infer(seed,ids):
   state('complex_refold',seed=seed,candidates=ids)
   run(f'seed{seed}',[sys.executable,'-u',str(w/'predict.py'),str(cal/'weights-xet'),*ids],dict(esm,ESM_SEED=str(seed),ESM_STATUS_FILE=f'status-{seed}.json'))
  ids=[control,*specs];infer(46,ids);hold=[]
  for cid in ids:
   m,a,b=data(46,cid);d=dict(candidate=cid,seed=46,A_to_D=a,D_to_A=b,ipsae_min=min(a,b))
   if cid in specs:
    x=specs[cid];ref=parser.get_structure('r',x['source'])[0]
    rms,j=compare(ref,m,x['target_chain'],x['binder_chain']);d.update(design_pose_RMSD_A=rms,design_Jaccard=j)
    if min(a,b)>=.5 and rms<=3 and j>=.6:hold.append(cid)
   out.append(d)
  if hold:
   infer(60,[control,*hold])
   for cid in (control,*hold):
    m,a,b=data(60,cid);rms,j=compare(data(46,cid)[0],m,'A','D')
    out.append(dict(candidate=cid,seed=60,A_to_D=a,D_to_A=b,ipsae_min=min(a,b),seed46_pose_RMSD_A=rms,seed46_Jaccard=j))
 (w/'registry.json').write_text(json.dumps(out,indent=2))
 state('complete',generated_scaffolds=len({x['backbone'] for x in designs}),inverse_folded=len(designs),geometry_pass=len(folds),single_fold_pass=len(rows),complex_nominees=len(nom),complex_evaluations=len(out))
except Exception as exc:
 state('failed',error=str(exc));raise

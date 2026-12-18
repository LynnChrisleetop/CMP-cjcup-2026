from pathlib import Path
import os,json,subprocess,sys,time,re,itertools
import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser,PDBParser,PDBIO,MMCIFIO
from Bio.SeqUtils import seq1,seq3
from scipy.spatial.distance import cdist
w=Path(__file__).resolve().parent
d=w/'px_independent'
base=w.parents[1].parents[2]
ref=PDBParser(QUIET=True).get_structure('target',w/'reference.pdb')
ref[0].detach_child('D')
cif=MMCIFParser(QUIET=True)
align=PairwiseAligner(match_score=2,mismatch_score=-3,open_gap_score=-5,extend_gap_score=-.5)
def fit(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((x-a).T@(y-b));r=u@np.diag([1,1,np.linalg.det(u@v)])@v
 return r,b-a@r
def chain_fit(c,t):
 a,b=list(c),list(t)
 match=align.align(''.join(seq1(x.resname) for x in a),''.join(seq1(x.resname) for x in b))[0]
 x,y=[],[]
 for (lo,hi),(lo2,hi2) in zip(*match.aligned):
  for i,j in zip(range(lo,hi),range(lo2,hi2)):
   if 'CA' in a[i] and 'CA' in b[j] and a[i].resname==b[j].resname:
    x.append(a[i]['CA'].coord);y.append(b[j]['CA'].coord)
 if len(x)<80:raise ValueError('target chain mapping below 80 matching CA atoms')
 return x,y
for _ in range(360):
 if (w/'GENERATION_OK').exists():break
 time.sleep(15)
else:raise TimeoutError('PXDesign generation not complete')
input_dir=d/'mpnn-inputs';input_dir.mkdir(exist_ok=True)
out=d/'outputs/intermediate_designs_inverse_folded';out.mkdir(parents=True,exist_ok=True)
t=base/'opt/cjcup-toolkit-v14'
audit=[]
for source in sorted((w/'designs').rglob('*_sample_*.cif'))[:4]:
 stem=source.stem;record={'source':str(source),'accepted':False};audit.append(record)
 try:
  model=cif.get_structure(stem,source)[0]
  binders=[k for k in model if len(k)==80]
  assert len(binders)==1, 'ambiguous 80-aa binder chain'
  binder=binders[0].copy();target=[k for k in model if k.id!=binder.id]
  assert len(target)==3, 'target is not a trimer'
  fits=[]
  for order in itertools.permutations('ABC'):
   pairs=[chain_fit(c,ref[0][i]) for c,i in zip(target,order)]
   x=np.concatenate([a for a,_ in pairs]);y=np.concatenate([b for _,b in pairs])
   r,t0=fit(x,y)
   good=np.argsort(np.linalg.norm(x@r+t0-y,axis=1))[:int(.8*len(x))]
   r,t0=fit(x[good],y[good])
   rms=float(np.sqrt(np.mean(np.sum((x[good]@r+t0-y[good])**2,axis=1))))
   fits.append((rms,order,r,t0))
  rms,order,r,t0=min(fits,key=lambda z:z[0])
  record.update(target_core_RMSD_A=rms,target_chain_permutation=''.join(order))
  assert rms<3, f'target RMSD {rms}'
  binder.id='D';raw=list(binder)
  for res in raw:binder.detach_child(res.id)
  for i,res in enumerate(raw,1):
   res.id=(' ',i,' ');res.resname='ALA'
   assert all(x in res for x in ('N','CA','C','O')), 'missing backbone atom'
   for atom in list(res):
    if atom.name not in ('N','CA','C','O'):res.detach_child(atom.id)
    else:atom.coord=atom.coord@r+t0
   binder.add(res)
  cn=max(np.linalg.norm(a['C'].coord-b['N'].coord) for a,b in zip(raw,raw[1:]))
  complex=ref.copy();complex[0].add(binder)
  target_atoms=[a.coord for a in ref.get_atoms() if a.element not in ('H','D')]
  overlap=cdist([a.coord for a in binder.get_atoms()],target_atoms).min()
  record.update(target_core_RMSD_A=rms,max_peptide_CN_A=float(cn),minimum_target_distance_A=float(overlap))
  assert cn<=1.8 and overlap>=1.5, 'binder discontinuity or target collision'
  pdb=input_dir/(stem+'.pdb')
  io=PDBIO();io.set_structure(complex);io.save(str(pdb))
  mp=d/'mpnn'/stem;mp.mkdir(parents=True,exist_ok=True)
  with (mp/'run.log').open('w') as log:
   subprocess.run([str(t/'modern-reuse-env/bin/python'),'-u',str(t/'ProteinMPNN/protein_mpnn_run.py'),'--pdb_path',str(pdb),'--pdb_path_chains','D','--out_folder',str(mp),'--num_seq_per_target','8','--sampling_temp','0.2','--batch_size','4','--use_soluble_model','--model_name','v_48_020','--omit_AAs','C','--seed','2201'],env=dict(os.environ,CUDA_VISIBLE_DEVICES='1',OMP_NUM_THREADS='4'),stdout=log,stderr=subprocess.STDOUT,check=True)
  lines=(mp/'seqs'/(stem+'.fa')).read_text().splitlines()
  candidates=[]
  for header,seq in zip(lines[2::2],lines[3::2]):
   seq=seq.split('/')[-1];m=re.search(r'(?<!global_)score=([0-9.]+)',header)
   if len(seq)==80 and m and 'C' not in seq and not re.search('N[^P][ST]',seq):candidates.append((float(m.group(1)),seq))
  seen=set()
  for score,seq in sorted(candidates):
   if seq in seen:continue
   seen.add(seq)
   for res,aa in zip(binder,seq):res.resname=seq3(aa).upper()
   io=MMCIFIO();io.set_structure(complex);io.save(str(out/(stem+'_'+str(len(seen)-1)+'.cif')))
   if len(seen)==2:break
  record.update(accepted=bool(seen),sequences=len(seen))
 except (ValueError,AssertionError) as exc:
  record['reason']=str(exc)
 (d/'px-sample-audit.json').write_text(json.dumps(audit,indent=2))
assert audit, 'No PXDesign CIF predictions found'
(d/'status.json').write_text(json.dumps(dict(stage='complete',generator='PXDesign',samples=len(audit)),indent=2))
esm='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
env=dict(os.environ,OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4')
for label,cmd in [('screen',[esm,'-P','-u',str(w/'screen.py'),d.name]),('finalize',[sys.executable,str(w/'finalize.py')])]:
 with (d/(label+'.log')).open('w') as log:
  subprocess.run(cmd,cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)

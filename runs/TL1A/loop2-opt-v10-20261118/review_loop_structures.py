from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.vectors import calc_dihedral,Vector
r=Path(__file__).resolve().parent;root=r.parent;af=root/'af2-standard-msa-v10-loop2-20261118'
def cif(path):
 d=MMCIF2Dict(str(path));out={}
 for i,ch in enumerate(d['_atom_site.label_asym_id']):
  if d['_atom_site.type_symbol'][i]=='H':continue
  out[(ch,int(d['_atom_site.label_seq_id'][i]),d['_atom_site.label_atom_id'][i])]=np.array([float(d['_atom_site.Cartn_'+a][i]) for a in 'xyz'])
 return out
def pdb(path):
 st=PDBParser(QUIET=True).get_structure('x',path)[0];assert [len(c) for c in st]==[164,164,164,80]
 return {(cid,i,a.name):np.array(a.coord,dtype=float) for cid,c in zip('ABCD',st) for i,res in enumerate(c,1) for a in res if a.element!='H'}
def ca(at,ch):return np.array([at[(ch,i,'CA')] for i in range(1,81 if ch=='D' else 165)])
def fit(a,b):
 am=a.mean(0);bm=b.mean(0);u,_,vt=np.linalg.svd((a-am).T@(b-bm));d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);rot=u@d@vt;t=bm-am@rot
 return rot,t,float(np.sqrt(np.mean(np.sum((a@rot+t-b)**2,axis=1))))
def internal(at):
 b={k:v for k,v in at.items() if k[0]=='D'};angles=[]
 for i in range(52,59):
  angle=lambda keys:float(np.degrees(calc_dihedral(*[Vector(b[('D',j,a)]) for j,a in keys])))
  angles.append({'pos':i,'phi':angle([(i-1,'C'),(i,'N'),(i,'CA'),(i,'C')]),'psi':angle([(i,'N'),(i,'CA'),(i,'C'),(i+1,'N')]),'omega_before':angle([(i-1,'CA'),(i-1,'C'),(i,'N'),(i,'CA')])})
 lengths=[float(np.linalg.norm(b[('D',i,'C')]-b[('D',i+1,'N')])) for i in range(51,59)]
 ta=np.array([v for k,v in at.items() if k[0]!='D']);bb=np.array(list(b.values()));hd=np.linalg.norm(ta[:,None]-bb[None,:],axis=-1)
 return {'loop_phi_psi_omega':angles,'loop_CN_lengths_A':lengths,'loop_CN_outside1_15_to1_5A':sum(not 1.15<d<1.5 for d in lengths),'interchain_heavy_clashes_under1_5A':int((hd<1.5).sum()),'interchain_min_distance_A':float(hd.min())}
items=json.loads((r/'selection.json').read_text())
sources=[('d20_v8_03',root/'of3-design2_0-interface-v8-20261118'),('d20_v9_02',root/'of3-design2_0-stability-v9-20261118')]+[(x['id'],root/('of3-design2_0-loop2-v10-followup-20261118' if x['id']=='d20_v10_05' else 'of3-design2_0-loop2-v10-20261118')) for x in items]
rows=[];outside=np.r_[0:51,58:80]
for sid,folder in sources:
 mf=folder/(sid+'.manifest.json');rf=af/sid/'results.json'
 if not mf.exists():continue
 manifest=json.loads(mf.read_text());ofmodels=[]
 for sample in manifest['samples']:
  at=cif(Path(manifest['output_dir'])/sample['structure']);ofmodels.append((sample['seed'],at))
  rows.append({'id':sid,'engine':'OF3','seed':sample['seed'],**internal(at)})
 extra_name={'d20_v8_03':'of3-design2_0-v8-confirm-20261118','d20_v9_02':'of3-design2_0-v9-confirm-20261118','d20_v10_02':'of3-design2_0-loop2-v10-confirm-20261118','d20_v10_04':'of3-design2_0-loop2-v10-confirm-20261118','d20_v10_05':'of3-design2_0-loop2-v10-followup-confirm-20261118'}.get(sid)
 if extra_name:
  extra=root/extra_name/(sid+'.manifest.json')
  if extra.exists():
   mm=json.loads(extra.read_text())
   for sample in mm['samples']:
    at=cif(Path(mm['output_dir'])/sample['structure']);ofmodels.append((sample['seed'],at));rows.append({'id':sid,'engine':'OF3','seed':sample['seed'],**internal(at)})
 for result in (json.loads(rf.read_text()) if rf.exists() else []):
  at=pdb(af/sid/(result['model']+'.pdb'));comparisons=[]
  for seed,ref in ofmodels:
   a,b=ca(at,'D'),ca(ref,'D');rot,t,rms=fit(a[outside],b[outside])
   loop_rms=float(np.sqrt(np.mean(np.sum((a[51:58]@rot+t-b[51:58])**2,axis=1))))
   opts=[]
   for perm in itertools.permutations('ABC'):
    rot2,t2,tr=fit(np.concatenate([ca(at,c) for c in 'ABC']),np.concatenate([ca(ref,c) for c in perm]))
    br=float(np.sqrt(np.mean(np.sum((a@rot2+t2-b)**2,axis=1))))
    opts.append((tr,br,perm))
   best=min(opts,key=lambda x:x[0]);best_pose=min(opts,key=lambda x:x[1])
   comparisons.append({'OF3_seed':seed,'binder_outside_loop_RMSD_A':rms,'loop_RMSD_after_outside_alignment_A':loop_rms,'target_RMSD_A':best[0],'binder_pose_RMSD_best_target_alignment_A':best[1],'minimum_binder_pose_RMSD_over_symmetries_A':best_pose[1]})
  rows.append({'id':sid,'engine':'AF2','model':result['model'],'seed':result['seed'],**internal(at),'AF2_OF3_comparisons':comparisons})
(r/'loop-structure-review.json').write_text(json.dumps(rows,indent=2))
for x in rows:
 if x['engine']=='AF2' and x['id'].startswith('d20_v10'):
  print(x['id'],x['model'],'loop_RMSD',[round(y['loop_RMSD_after_outside_alignment_A'],2) for y in x['AF2_OF3_comparisons']],'bad_bonds',x['loop_CN_outside1_15_to1_5A'],'clashes',x['interchain_heavy_clashes_under1_5A'])

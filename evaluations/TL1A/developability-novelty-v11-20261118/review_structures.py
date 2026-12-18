from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A'
parser=PDBParser(QUIET=True)
def pdb(path):
 m=parser.get_structure('x',str(path))[0]
 return [[{'resnum':res.id[1],'name':a.name,'xyz':np.asarray(a.coord,dtype=float),'plddt':a.bfactor} for res in ch for a in res if a.element!='H'] for ch in m if any(a.name=='CA' for a in ch.get_atoms())]
def cif(path):
 d=MMCIF2Dict(str(path));out=[]
 for ch in dict.fromkeys(d['_atom_site.label_asym_id']):
  atoms=[]
  for i,ci in enumerate(d['_atom_site.label_asym_id']):
   if ci==ch and d['_atom_site.type_symbol'][i]!='H':atoms.append({'resnum':int(d['_atom_site.label_seq_id'][i]),'name':d['_atom_site.label_atom_id'][i],'xyz':np.array([float(d['_atom_site.'+k][i]) for k in ['Cartn_x','Cartn_y','Cartn_z']]),'plddt':float(d['_atom_site.B_iso_or_equiv'][i])})
  out.append(atoms)
 return out
def ca(ch):return np.array([a['xyz'] for a in ch if a['name']=='CA'])
def transform(x,y):
 xm=x.mean(0);ym=y.mean(0);u,_,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v
 return rot,ym-xm@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=-1))))
mono=[]
for f in (r/'monomer-validation').glob('*/results.json'):
 sid=f.parent.name
 for rec in json.loads(f.read_text()):
  a=ca(pdb(f.parent/(rec['model']+'.pdb'))[0]);b=ca(pdb(runs/'af2-standard-msa-v11-20261118'/sid/(rec['model']+'.pdb'))[-1])
  rot,tr=transform(a,b);fit=rms(a@rot+tr,b)
  idx=np.r_[np.arange(51),np.arange(58,80)];rot,tr=transform(a[idx],b[idx])
  mono.append({**rec,'all_CA_RMSD_to_bound_same_AF2_model_A':fit,'loop2_RMSD_after_nonloop_fit_A':rms(a[51:58]@rot+tr,b[51:58])})
(r/'monomer-review.json').write_text(json.dumps(mono,indent=2))
full=[];glyco=[]
def analyze(chains,sid,engine,replicate,targetlen,source):
 assert [len(ca(ch)) for ch in chains]==[targetlen]*3+[80]
 binder=ca(chains[-1]);old=pdb(runs/'af2-standard-msa-v11-20261118'/sid/'model_1.pdb')
 oldtarget=np.concatenate([ca(ch) for ch in old[:3]]);oldb=ca(old[-1])
 off=16 if targetlen==180 else 0
 if targetlen==180:
  fits=[]
  for perm in itertools.permutations(range(3)):
   core=np.concatenate([ca(chains[i])[off:] for i in perm])
   rot,tr=transform(core,oldtarget);fits.append({'target_core_RMSD_A':rms(core@rot+tr,oldtarget),'binder_pose_RMSD_A':rms(binder@rot+tr,oldb),'permutation':list(perm)})
  good=[f for f in fits if f['target_core_RMSD_A']<2]
  best=min(good or fits,key=lambda f:f['binder_pose_RMSD_A'])
  idx=np.r_[np.arange(51),np.arange(58,80)];rot,tr=transform(binder[idx],oldb[idx])
  tail=np.array([a['xyz'] for ch in chains[:3] for a in ch if a['resnum']<=16])
  ba=np.array([a['xyz'] for a in chains[-1]])
  full.append({'id':sid,'engine':engine,'replicate':replicate,**best,'all_symmetry_fits':fits,'loop2_RMSD_to_core_model1_after_nonloop_fit_A':rms(binder[51:58]@rot+tr,oldb[51:58]),'N_tail_min_binder_heavy_distance_A':float(np.linalg.norm(tail[:,None]-ba[None,:],axis=-1).min()),'source':source})
 ba=np.array([a['xyz'] for a in chains[-1]])
 for pos in [133,229]:
  local=pos-(71 if targetlen==180 else 87)
  sites=[]
  for i,ch in enumerate(chains[:3]):
   site=[a['xyz'] for a in ch if a['resnum']==local and a['name']=='ND2']
   if site:sites.append({'target_chain_index':i,'ND2_to_binder_min_A':float(np.linalg.norm(np.array(site)[:,None]-ba[None,:],axis=-1).min())})
  glyco.append({'id':sid,'engine':engine,'target_length':targetlen,'replicate':replicate,'uniprot_N_position':pos,'sites':sites,'note':'Sequence-predicted UniProt glycosylation site; unglycosylated geometry only, not a glycan clash test or confirmation of assay glycosylation.'})
for name in ['af2-standard-msa-v11-20261118','af2-standard-fulltarget-v11-20261118']:
 for sid in ['d20_v11_07','d20_v11_06','d20_v10_05']:
  f=runs/name/sid/'results.json'
  if not f.exists():continue
  for rec in json.loads(f.read_text()):
   path=f.parent/(rec['model']+'.pdb')
   analyze(pdb(path),sid,'AF2',rec['model'],180 if 'fulltarget' in name else 164,str(path))
for mf in (runs/'of3-fulltarget-v11-20261118').glob('*.manifest.json'):
 man=json.loads(mf.read_text());sid=mf.name.replace('.manifest.json','')
 for s in man['samples']:
  path=Path(man['output_dir'])/s['structure']
  analyze(cif(path),sid,'OF3','seed'+str(s['seed']),180,str(path))
(r/'full-target-structure-review.json').write_text(json.dumps(full,indent=2))
(r/'glycosylation-proximity-review.json').write_text(json.dumps(glyco,indent=2))
print('structural reviews',len(mono),len(full),len(glyco))

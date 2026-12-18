from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent
def read(path):
 d=MMCIF2Dict(str(path));coords=np.array([[float(d['_atom_site.Cartn_'+a][i]) for a in 'xyz'] for i in range(len(d['_atom_site.label_atom_id']))])
 ids=d['_atom_site.label_asym_id'];names=d['_atom_site.label_atom_id'];res=np.array(d['_atom_site.label_seq_id'],int)
 xyz={ch:coords[[i for i,(c,n) in enumerate(zip(ids,names)) if c==ch and n=='CA']] for ch in set(ids)}
 return d,coords,ids,names,res,xyz
def align(a,b):
 ac=a.mean(0);bc=b.mean(0);u,_,vt=np.linalg.svd((a-ac).T@(b-bc));q=np.eye(3);q[-1,-1]=np.linalg.det(u@vt);rot=u@q@vt
 return rot,bc-ac@rot,float(np.sqrt(np.mean(np.sum(((a-ac)@rot-(b-bc))**2,1))))
out=[]
for name in ['bg7_design_2_0','bg7_design_3_1']:
 m=json.loads((r/(name+'.manifest.json')).read_text());root=Path(m['output_dir']);models=[]
 for sample in m['samples']:
  d,coords,ids,names,res,xyz=read(root/sample['structure'])
  c=json.loads((root/sample['confidence']).read_text());mapping=json.loads((root/sample['mapping']).read_text())
  ti=[x['token_index'] for x in mapping['tokens'] if x['chain_id'] in 'ABC'];bi=[x['token_index'] for x in mapping['tokens'] if x['chain_id']=='D']
  assert len(ti)==492 and len(bi)==80
  pae=np.array(c['pae']);target=np.concatenate([xyz[x] for x in 'ABC'])
  ca=np.linalg.norm(target[:,None]-xyz['D'][None,:],axis=-1);mask=ca<10
  a=[i for i,ch in enumerate(ids) if ch in 'ABC' and d['_atom_site.type_symbol'][i]!='H'];b=[i for i,ch in enumerate(ids) if ch=='D' and d['_atom_site.type_symbol'][i]!='H']
  hd=np.linalg.norm(coords[a][:,None]-coords[b][None,:],axis=-1)
  contacts=np.argwhere(hd<4.5)
  pairs=sorted(set((ids[a[i]],int(res[a[i]]),int(res[b[j]])) for i,j in contacts))
  hotspots={ch+str(index):float(np.linalg.norm(xyz[ch][index-1]-xyz['D'],axis=1).min()) for ch in 'ABC' for index in [71,122,148]}
  x={'sequence_id':name,'seed':sample['seed'],'heavy_atom_contacts_under4_5A':int(len(contacts)),'contact_residue_pairs':pairs,'heavy_atom_pairs_under1_5A':int((hd<1.5).sum()),'min_heavy_atom_distance_A':float(hd.min()),'CA_contact_PAE_target_to_binder_mean_A':float(pae[np.ix_(ti,bi)][mask].mean()) if mask.any() else None,'CA_contact_PAE_binder_to_target_mean_A':float(pae[np.ix_(bi,ti)].T[mask].mean()) if mask.any() else None,'target_hotspot_min_binder_CA_distances_A':hotspots}
  out.append(x);models.append(xyz)
 first,second=models
 options=[]
 for order in itertools.permutations('ABC'):
  rot,shift,tr=align(np.concatenate([first[ch] for ch in order]),np.concatenate([second[ch] for ch in 'ABC']))
  br=float(np.sqrt(np.mean(np.sum((first['D']@rot+shift-second['D'])**2,axis=1))))
  options.append({'target_CA_RMSD_A':tr,'binder_pose_RMSD_after_target_alignment_A':br,'chain_permutation':order})
 best=min(options,key=lambda a:a['target_CA_RMSD_A'])
 out.append({'sequence_id':name,'seed_consistency':best})
(r/'priority-geometry-review.json').write_text(json.dumps(out,indent=2))
for x in out:print(json.dumps({k:v for k,v in x.items() if k not in ['contact_residue_pairs','target_hotspot_min_binder_CA_distances_A']}))

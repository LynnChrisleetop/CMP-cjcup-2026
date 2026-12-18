from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
p=r.parents[2]
parse=PDBParser(QUIET=True)
ref=parse.get_structure('ref',r.parent/'design2_0-interface-opt-v8-20261118/refine_v8_03/source_OF3.pdb')[0]
exp=parse.get_structure('exp',p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb')[0]
def ca(c):return np.array([x['CA'].coord for x in c if 'CA' in x],dtype=float)
def fit(x,y):
 xm=x.mean(0);ym=y.mean(0);u,s,v=np.linalg.svd((x-xm).T@(y-ym));rot=u@v
 if np.linalg.det(rot)<0:u[:,-1]*=-1;rot=u@v
 trans=ym-xm@rot
 return rot,trans,float(np.sqrt(np.mean(np.sum((x@rot+trans-y)**2,axis=1))))
def targetfit(st,reference):
 xyz=np.concatenate([ca(st[c]) for c in 'ABC']);out=[]
 for perm in itertools.permutations('ABC'):
  y=np.concatenate([ca(reference[c]) for c in perm]);rot,t,rms=fit(xyz,y)
  pose=float(np.sqrt(np.mean(np.sum((ca(st['D'])@rot+t-ca(ref['D']))**2,axis=1)))) if reference is ref else None
  out.append({'perm':''.join(perm),'target_RMSD_A':rms,'binder_pose_RMSD_A':pose})
 return sorted(out,key=lambda x:x['target_RMSD_A'])
rows=[]
for sid in ['parent','d20_v8_03','d20_v9_01','d20_v9_02','d20_v8_03_queryonly']:
 ref=parse.get_structure('ref',r/'references/of3_v9_02_seed42.pdb')[0] if sid=='d20_v9_02' else parse.get_structure('ref',r.parent/'design2_0-interface-opt-v8-20261118/refine_v8_03/source_OF3.pdb')[0]
 f=r/sid/'results.json'
 if not f.exists():continue
 for result in json.loads(f.read_text()):
  name=result['model'];st=parse.get_structure(name,r/sid/(name+'.pdb'))[0]
  original_chain_ids=[c.id for c in st]
  assert [len(c) for c in st]==[164,164,164,80]
  st={k:c for k,c in zip('ABCD',st)}
  z=np.load(r/sid/(name+'.npz'))
  c1=np.concatenate([ca(st[c]) for c in 'ABC']);c2=ca(st['D'])
  d=np.linalg.norm(c1[:,None,:]-c2[None,:,:],axis=-1);contacts=d<10
  th=np.array([a.coord for c in 'ABC' for a in st[c].get_atoms() if a.element!='H'])
  bh=np.array([a.coord for a in st['D'].get_atoms() if a.element!='H'])
  dd=np.linalg.norm(th[:,None,:]-bh[None,:,:],axis=-1)
  aligned=targetfit(st,ref);pe=targetfit(st,exp)[0]
  row={**result,'OF3_reference_sequence':('d20_v9_02' if sid=='d20_v9_02' else 'd20_v8_03'),'PDB_chain_ids':original_chain_ids,'target_RMSD_to_experiment_A':pe['target_RMSD_A'],'target_alignment_to_OF3':aligned[0],'minimum_binder_pose_RMSD_over_symmetries_A':min(x['binder_pose_RMSD_A'] for x in aligned),'binder_intrinsic_RMSD_to_OF3_A':fit(c2,ca(ref['D']))[2],'heavy_contacts_under4_5A':int((dd<4.5).sum()),'heavy_clashes_under1_5A':int((dd<1.5).sum()),'min_heavy_distance_A':float(dd.min()),'CA_contact_pairs_under10A':int(contacts.sum()),'contact_PAE_target_to_binder_A':float(z['pae_angstrom'][:492,492:][contacts].mean()) if contacts.any() else None,'contact_PAE_binder_to_target_A':float(z['pae_angstrom'][492:,:492].T[contacts].mean()) if contacts.any() else None}
  rows.append(row)
(r/'geometry-review.json').write_text(json.dumps(rows,indent=2))
for row in rows:print(json.dumps({k:row[k] for k in ['id','model','binder_group_iptm','binder_pair_iptm','binder_pLDDT','target_pLDDT','target_RMSD_to_experiment_A','minimum_binder_pose_RMSD_over_symmetries_A','contact_PAE_target_to_binder_A','heavy_clashes_under1_5A']}))

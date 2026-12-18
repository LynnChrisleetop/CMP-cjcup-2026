from pathlib import Path
import json,itertools,numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import PDBParser
root=Path(__file__).resolve().parent;p=root.parent
def cif(path):
 d=MMCIF2Dict(str(path))
 return {ch:np.array([[float(d['_atom_site.Cartn_'+a][i]) for a in 'xyz'] for i,n in enumerate(d['_atom_site.label_atom_id']) if n=='CA' and d['_atom_site.label_asym_id'][i]==ch]) for ch in set(d['_atom_site.label_asym_id'])}
def fit(a,b):
 ac=a.mean(0);bc=b.mean(0);u,_,vt=np.linalg.svd((a-ac).T@(b-bc));q=np.eye(3);q[-1,-1]=np.linalg.det(u@vt);rot=u@q@vt
 return rot,bc-ac@rot,float(np.sqrt(np.mean(np.sum(((a-ac)@rot-(b-bc))**2,1))))
def compare(t,b,ref_t,ref_b):
 candidates=[]
 for order in itertools.permutations(range(3)):
  a=np.concatenate([t[i*164:(i+1)*164] for i in order])
  rot,shift,tr=fit(a,ref_t);br=float(np.sqrt(np.mean(np.sum((b@rot+shift-ref_b)**2,1))))
  candidates.append((tr,br,order))
 tr,br,order=min(candidates)
 dist=np.linalg.norm(t[:,None]-b[None,:],axis=-1)
 return {'target_RMSD_A':tr,'binder_pose_RMSD_A':br,'binder_intrinsic_fold_RMSD_A':fit(b,ref_b)[2],'target_chain_permutation':order,'min_interface_CA_A':float(dist.min()),'CA_pairs_under10A':int((dist<10).sum())}
v=p/'of3-boltzgen-v7-validation-20261118';m=json.loads((v/'bg7_design_2_0.manifest.json').read_text())
c=cif(Path(m['output_dir'])/m['samples'][0]['structure']);rt=np.concatenate([c[ch] for ch in 'ABC']);rb=c['D']
out={}
g=cif(p/'boltzgen-v7-helical80-20261118/outputs/intermediate_designs/design_2.cif')
out['generated_vs_OF3_seed42']=compare(np.concatenate([g[ch] for ch in 'BCD']),g['A'],rt,rb)
old=p/'l4-bg7_design_2_0-validation-20261118/bg7_design_2_0_model1.pdb'
ca=np.array([a.coord for a in PDBParser(QUIET=True).get_structure('s',old).get_atoms() if a.name=='CA']);assert ca.shape==(572,3)
out['original_monomer_query_vs_OF3_seed42']=compare(ca[:492],ca[492:],rt,rb)
for directory in root.iterdir():
 if directory.is_dir():
  for f in directory.glob('model*.npz'):
   d=np.load(f);ca=d['atom_positions'][:,1];assert ca.shape==(572,3)
   out[directory.name+'/'+f.stem]=compare(ca[:492],ca[492:],rt,rb)
(root/'geometry-comparison.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))

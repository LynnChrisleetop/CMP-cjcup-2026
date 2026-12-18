from pathlib import Path
import json,numpy as np,itertools
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
r=Path(__file__).resolve().parent
p=r.parents[2]
ref=PDBParser(QUIET=True).get_structure('t',p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb')[0]
refxyz=np.concatenate([np.array([x['CA'].coord for x in ref[ch] if 'CA' in x]) for ch in 'ABC'])
def fit(x,y):
 xc=x-x.mean(0);yc=y-y.mean(0);u,s,v=np.linalg.svd(xc.T@yc);d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v
 return float(np.sqrt(np.mean(np.sum((xc@rot-yc)**2,axis=1))))
out=[]
for mf in r.glob('*.manifest.json'):
 m=json.loads(mf.read_text());root=Path(m['output_dir'])
 for sample in m['samples']:
  maps=json.loads((root/sample['mapping']).read_text());c=json.loads((root/sample['confidence']).read_text());summary=json.loads((root/sample['summary']).read_text())
  pae=np.asarray(c['pae']);plddt=np.asarray(c['plddt'])
  means={ch:float(plddt[[a['atom_index'] for a in maps['atoms'] if a['chain_id']==ch and a['atom_name']=='CA']].mean()) for ch in 'ABCD'}
  ti=[x['token_index'] for x in maps['tokens'] if x['chain_id'] in 'ABC'];bi=[x['token_index'] for x in maps['tokens'] if x['chain_id']=='D']
  ab=pae[np.ix_(ti,bi)];ba=pae[np.ix_(bi,ti)]
  cif=MMCIF2Dict(str(root/sample['structure']))
  coords=np.array(list(zip(cif['_atom_site.Cartn_x'],cif['_atom_site.Cartn_y'],cif['_atom_site.Cartn_z'])),dtype=float)
  ids=cif['_atom_site.label_asym_id'];names=cif['_atom_site.label_atom_id']
  xyz={ch:coords[[i for i,(cid,an) in enumerate(zip(ids,names)) if cid==ch and an=='CA']] for ch in 'ABCD'}
  assert all(len(xyz[ch])==180 for ch in 'ABC') and len(xyz['D'])==len(json.loads((r/(mf.name.replace('.manifest.json','')+'.json')).read_text())['chains'][-1]['sequence'])
  target_rmsd=min(fit(np.concatenate([xyz[ch][16:] for ch in order]),refxyz) for order in itertools.permutations('ABC'))
  distances=np.linalg.norm(np.concatenate([xyz[ch] for ch in 'ABC'])[:,None,:]-xyz['D'][None,:,:],axis=-1)
  rec={'sequence_id':mf.name.replace('.manifest.json',''),'seed':sample['seed'],'CA_mean_plddt':means,'target_trimer_CA_RMSD_best_chain_permutation_A':target_rmsd,'target_monomer_CA_RMSD_A':{ch:fit(xyz[ch][16:],refxyz[:164]) for ch in 'ABC'},'global_iptm':summary.get('iptm'),'binder_chain_pair_iptm':{k:v for k,v in summary['chain_pair_iptm'].items() if 'D' in k},'PAE_target_to_binder_mean_A':float(ab.mean()),'PAE_binder_to_target_mean_A':float(ba.mean()),'PAE_target_to_binder_min_A':float(ab.min()),'PAE_binder_to_target_min_A':float(ba.min()),'min_interchain_CA_distance_A':float(distances.min()),'CA_pairs_under10A':int(np.count_nonzero(distances<10))}
  out.append(rec)
(r/'review.json').write_text(json.dumps(out,indent=2))
for x in out:print(json.dumps(x))

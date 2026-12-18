from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent
target=(r.parent/'of3-v6-crosscheck-20261118/target.fasta').read_text().splitlines()[1]
ref={}
for l in (r/'target_ABC.pdb').read_text().splitlines():
 if l.startswith('ATOM') and l[12:16].strip()=='CA':ref.setdefault(l[21],[]).append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
def rmsd(a,b):
 a=a-a.mean(0);b=b-b.mean(0);u,_,vt=np.linalg.svd(a.T@b);q=np.eye(3);q[-1,-1]=np.linalg.det(u@vt)
 return float(np.sqrt(np.mean(np.sum((a@u@q@vt-b)**2,axis=1))))
results=[]
for folder in ['intermediate_designs','intermediate_designs_inverse_folded']:
 for p in sorted((r/'outputs'/folder).glob('*.cif')):
  if not p.with_suffix('.npz').exists():continue
  d=MMCIF2Dict(str(p));n=len(d['_atom_site.label_atom_id'])
  xyz=np.array([[float(d['_atom_site.Cartn_'+axis][i]) for axis in 'xyz'] for i in range(n)])
  caidx=[i for i,a in enumerate(d['_atom_site.label_atom_id']) if a=='CA']
  chains=[d['_atom_site.label_asym_id'][i] for i in caidx]
  resnames=[d['_atom_site.label_comp_id'][i] for i in caidx]
  ca=xyz[caidx];m=np.load(p.with_suffix('.npz'));mask=m['design_mask'].astype(bool)
  assert len(mask)==len(ca)
  bc=sorted(set(c for c,b in zip(chains,mask) if b));assert len(bc)==1,bc
  bc=bc[0];tc=sorted(set(chains)-{bc});assert len(tc)==3,tc
  seqs={c:''.join(seq1(a) for a,ch in zip(resnames,chains) if ch==c) for c in set(chains)}
  assert all(seqs[c]==target for c in tc),seqs
  assert all((c==bc)==bool(b) for c,b in zip(chains,mask))
  dist=np.linalg.norm(ca[mask][:,None]-ca[~mask][None,:],axis=-1)
  bi=[i for i in range(n) if d['_atom_site.label_asym_id'][i]==bc and d['_atom_site.type_symbol'][i]!='H' and np.linalg.norm(xyz[i])>1e-6]
  ti=[i for i in range(n) if d['_atom_site.label_asym_id'][i] in tc and d['_atom_site.type_symbol'][i]!='H' and np.linalg.norm(xyz[i])>1e-6]
  hd=np.linalg.norm(xyz[bi][:,None]-xyz[ti][None,:],axis=-1)
  scores=[]
  for perm in itertools.permutations('ABC'):
   a=np.concatenate([ca[np.array(chains)==c] for c in tc])
   b=np.concatenate([np.array(ref[c]) for c in perm]);scores.append((rmsd(a,b),dict(zip(tc,perm))))
  best=min(scores,key=lambda x:x[0])
  hotspots=[]
  if 'binding_type' in m:
   for j in np.flatnonzero(m['binding_type']):
    hotspots.append({'output_chain':chains[j],'index':int(d['_atom_site.label_seq_id'][caidx[j]]),'residue':resnames[j],'min_binder_CA_distance_A':float(np.linalg.norm(ca[mask]-ca[j],axis=1).min())})
  result={'file':str(p.relative_to(r)),'stage':folder,'binder_chain':bc,'binder_length':len(seqs[bc]),'binder_sequence':seqs[bc],'target_chains':tc,'target_sequences_exact':True,'target_trimer_CA_RMSD_A':best[0],'output_target_to_input_chain':best[1],'min_interface_CA_A':float(dist.min()),'interface_CA_pairs_under10A':int((dist<10).sum()),'min_interface_heavy_atom_A':float(hd.min()),'heavy_atom_metrics_scope':'nonzero-coordinate atoms only; IFold sidechains may be unmodeled','binder_zero_coordinate_atoms':int(sum(d['_atom_site.label_asym_id'][i]==bc and np.linalg.norm(xyz[i])<=1e-6 for i in range(n))),'interface_heavy_pairs_under1_5A':int((hd<1.5).sum()),'hotspots':hotspots,'qualified':False,'note':'Generated geometry only; requires independent sequence/complex validation.'}
  results.append(result)
(r/'generated-review.json').write_text(json.dumps(results,indent=2))
for x in results:print(json.dumps({k:v for k,v in x.items() if k not in ['binder_sequence','hotspots']}))

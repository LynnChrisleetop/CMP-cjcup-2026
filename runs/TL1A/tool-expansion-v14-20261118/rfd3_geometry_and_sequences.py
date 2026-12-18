
from pathlib import Path
import argparse,gzip,io,json,itertools,subprocess,os
import numpy as np
from Bio.PDB import MMCIFParser,PDBParser,PDBIO
from Bio.SeqUtils import seq1
p=argparse.ArgumentParser();p.add_argument('--artifacts',type=Path,required=True);a=p.parse_args()
r=Path(__file__).resolve().parent
source=PDBParser(QUIET=True).get_structure('t',str(r/'inputs/target_core_ABC.pdb'))[0]
source_seq={c.id:''.join(seq1(x.resname) for x in c if x.id[0]==' ') for c in source}
def fit(x,y):
 xc=x.mean(0);yc=y.mean(0);u,s,vt=np.linalg.svd((x-xc).T@(y-yc));d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);rot=u@d@vt
 return float(np.sqrt(np.mean(np.sum(((x-xc)@rot-(y-yc))**2,axis=1))))
rows=[]
for file in sorted(a.artifacts.glob('*.cif.gz')):
 with gzip.open(file,'rt') as f:st=MMCIFParser(QUIET=True).get_structure(file.stem,f)
 model=st[0];chains=list(model)
 seqs={c.id:''.join(seq1(x.resname) for x in c if x.id[0]==' ') for c in chains}
 binder=[c for c in chains if len(seqs[c.id])==80];targets=[c for c in chains if len(seqs[c.id])==164]
 rec={'file':str(file),'chain_lengths':{k:len(v) for k,v in seqs.items()},'admission':'fail'}
 if len(binder)!=1 or len(targets)!=3:rec['reason']='chain lengths';rows.append(rec);continue
 b=binder[0];assert all(seqs[c.id] in source_seq.values() for c in targets)
 bc=np.array([x['CA'].coord for x in b]);tc=np.concatenate([np.array([x['CA'].coord for x in c]) for c in targets])
 refcoords=[np.array([x['CA'].coord for x in source[c]]) for c in 'ABC']
 trms=min(fit(tc,np.concatenate(perm)) for perm in itertools.permutations(refcoords))
 step=np.linalg.norm(bc[1:]-bc[:-1],axis=1)
 bb=np.array([x.coord for x in b.get_atoms() if x.name in ['N','CA','C','O']])
 tb=np.array([x.coord for c in targets for x in c.get_atoms() if x.name in ['N','CA','C','O']])
 dist=np.linalg.norm(bb[:,None]-tb[None,:],axis=-1)
 capair=np.linalg.norm(bc[:,None]-tc[None,:],axis=-1)
 rec.update(target_CA_RMSD=trms,binder_CA_step_min=float(step.min()),binder_CA_step_max=float(step.max()),minimum_interchain_backbone_distance=float(dist.min()),backbone_atom_pairs_below_1_8_A=int((dist<1.8).sum()),CA_pairs_below_8_A=int((capair<8).sum()))
 good=trms<0.5 and step.min()>3.4 and step.max()<4.2 and not (dist<1.8).any() and (capair<8).sum()>=5
 rec['admission']='pass_geometry_only' if good else 'fail_geometry'
 dest=r/'rfd3-solmpnn'/file.name.replace('.cif.gz','');dest.mkdir(parents=True,exist_ok=True)
 original=[c.id for c in targets]+[b.id]
 for c in chains:model.detach_child(c.id)
 for i,c in enumerate(targets+[b]):
  c.id='ABCD'[i]
  for j,res in enumerate(list(c),1):
   c.detach_child(res.id);res.id=(' ',j,' ');c.add(res)
  model.add(c)
 writer=PDBIO();writer.set_structure(st);writer.save(str(dest/'input.pdb'))
 (dest/'chain-map.json').write_text(json.dumps(dict(zip(original,'ABCD')),indent=2))
 if good:
  toolkit=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/ProteinMPNN')
  env={**os.environ,'CUDA_VISIBLE_DEVICES':'','OMP_NUM_THREADS':'4','MKL_NUM_THREADS':'4'}
  cmd=[str(Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/boltzgen-v6-env/bin/python')),str(toolkit/'protein_mpnn_run.py'),'--pdb_path',str(dest/'input.pdb'),'--pdb_path_chains','D','--out_folder',str(dest/'sequences'),'--num_seq_per_target','2','--sampling_temp','0.1','--seed','42','--batch_size','1','--use_soluble_model']
  with (dest/'solmpnn.log').open('w') as log:subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
  fasta=dest/'sequences/seqs/input.fa';assert fasta.exists()
  sequences=[line.strip() for line in fasta.read_text().splitlines() if line and not line.startswith('>')]
  assert len(sequences)==3 and all(len(x)==80 for x in sequences)
  rec['new_sequences']=2;rec['status']='unvalidated research sequences; not qualified candidates'
 (dest/'geometry.json').write_text(json.dumps(rec,indent=2));rows.append(rec)
(r/'rfd3-geometry-summary.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))

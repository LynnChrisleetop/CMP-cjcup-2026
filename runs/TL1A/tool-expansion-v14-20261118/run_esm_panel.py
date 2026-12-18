from pathlib import Path
import argparse,json,time,hashlib,os
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--model');p.add_argument('--preflight',action='store_true');p.add_argument('--loops',type=int,default=3);p.add_argument('--steps',type=int,default=50);a=p.parse_args()
os.environ.setdefault('OMP_NUM_THREADS','8')
import numpy as np,torch
from esm.models.esmfold2 import ESMFold2InputBuilder,ProteinInput,StructurePredictionInput,EsmFold2HFAdapter
from esm.utils.msa import MSA
r=a.root;panel=json.loads((r/'panel.json').read_text());msa_path=r/'inputs/target.a3m'
assert hashlib.sha256(msa_path.read_bytes()).hexdigest()==panel['target_MSA_sha256']
msa=MSA.from_a3m(msa_path);assert len(msa.entries)==1024;assert msa.entries[0].sequence==panel['target']
builder=ESMFold2InputBuilder()
if not a.preflight:
 try:from transformers.models.esmfold2.modeling_esmfold2 import EsmFold2Model as Model
 except ImportError:from transformers.models.esmfold2.modeling_esmfold2 import ESMFold2Model as Model
 model=EsmFold2HFAdapter(Model.from_pretrained(a.model,dtype=torch.bfloat16,local_files_only=True).to('cuda').eval()).eval()
for sid,seq in panel['binders'].items():
 out=r/'esmfold2'/sid;out.mkdir(parents=True,exist_ok=True)
 spi=StructurePredictionInput(sequences=[ProteinInput(id=['A','B','C'],sequence=panel['target'],msa=msa),ProteinInput(id='D',sequence=seq,msa=None)])
 features,infos=builder.prepare_input(spi,seed=42,device='cpu')
 assert [x.chain_id for x in infos]==list('ABCD')
 assert list(np.unique(features['asym_id'].numpy(),return_counts=True)[1])==[180,180,180,80]
 from esm.models.esmfold2.prepare_input import MSA_GAP_TOKEN_ID
 assert (features['msa'][0,1:,540:]==MSA_GAP_TOKEN_ID).all(), 'binder nonquery rows must contain only gaps'
 info=[{k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in vars(x).items() if k in ['chain_id','sequence','entity_id','chain_type','token_offset','residue_index']} for x in infos]
 evidence={'target_MSA_sha256':panel['target_MSA_sha256'],'target_rows':len(msa.entries),'binder_MSA':'query_only','chains':info,'feature_shapes':{k:list(v.shape) for k,v in features.items() if hasattr(v,'shape')},'seed':42,'num_samples':1,'loops':a.loops,'steps':a.steps,'templates':False}
 (out/'input-validation.json').write_text(json.dumps(evidence,indent=2))
 if a.preflight:continue
 if (out/'COMPLETE').exists():continue
 started=time.monotonic();torch.cuda.reset_peak_memory_stats()
 with torch.inference_mode():
  result=builder.fold(model,spi,num_loops=a.loops,num_sampling_steps=a.steps,num_diffusion_samples=1,seed=42,complex_id=sid)
 mc=result.complex
 (out/'model.cif').write_text(mc.to_mmcif())
 mapping={'chain_lookup':mc.metadata.chain_lookup,'token_sequence':mc.sequence,'token_chain_id':mc.chain_id.tolist(),'token_to_atoms':mc.token_to_atoms.tolist(),'atom_names':mc.atom_names.tolist(),'atom_elements':mc.atom_elements.tolist(),'token_plddt':mc.plddt.tolist()}
 (out/'mapping.json').write_text(json.dumps(mapping))
 np.save(out/'atom_positions.npy',mc.atom_positions)
 arrays={}
 for k in ['pae','plddt','pair_chains_iptm','residue_index','entity_id']:
  v=getattr(result,k,None)
  if v is not None:arrays[k]=v.detach().cpu().float().numpy() if isinstance(v,torch.Tensor) else np.asarray(v)
 assert arrays['pae'].shape==(620,620),arrays['pae'].shape
 assert np.isfinite(arrays['pae']).all() and np.isfinite(arrays['plddt']).all()
 np.savez_compressed(out/'confidence.npz',**arrays)
 metrics={'ptm':float(result.ptm),'iptm':float(result.iptm),'plddt_mean':float(arrays['plddt'].mean()),'seconds':time.monotonic()-started,'peak_allocated_MiB':torch.cuda.max_memory_allocated()/2**20}
 (out/'metrics.json').write_text(json.dumps(metrics,indent=2));(out/'COMPLETE').write_text('native prediction completed; independent coordinate mapping audit pending')
 print(sid,metrics,flush=True)

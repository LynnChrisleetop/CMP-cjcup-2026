from pathlib import Path
import os,json,time,datetime,traceback
import numpy as np
import jax.numpy as jnp
from colabdesign import mk_afdesign_model
from colabdesign.af.alphafold.common import confidence,residue_constants
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
p=base/'personal/DPcompetition/changjiang-cup-2026'
mode=json.loads((r/'settings.json').read_text())
def state(stage,**kw):(r/'status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 state('loading')
 seq=(r.parent/'parent-sequence.txt').read_text().strip()
 model=mk_afdesign_model(protocol='binder',num_recycles=3,data_dir=str(base/'root/.cache/changjiang-cup-2026/af2-params'),use_multimer=True,use_initial_guess=False,use_initial_atom_pos=False)
 model.prep_inputs(pdb_filename=str(p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb'),chain='A,B,C',binder_len=80,rm_target_seq=False,rm_target_sc=False,seed=42)
 assert model._target_len==492 and model._binder_len==80
 target=''.join(residue_constants.restypes[int(a)] for a in model._inputs['batch']['aatype'][:492])
 expected=(p/'runs/TL1A/of3-v6-crosscheck-20261118/target.fasta').read_text().splitlines()[1]
 assert target==expected*3
 before={k:np.asarray(model._inputs[k]).tolist() for k in ['asym_id','entity_id','sym_id']}
 if mode['physical_chains']:
  model._inputs.update(asym_id=np.repeat(np.arange(4),[164,164,164,80]),entity_id=np.repeat([0,0,0,1],[164,164,164,80]),sym_id=np.repeat([0,1,2,0],[164,164,164,80]))
 after={k:np.asarray(model._inputs[k]).tolist() for k in ['asym_id','entity_id','sym_id']}
 (r/'input-audit.json').write_text(json.dumps({'before':before,'after':after,'sequence_exact':True,'target_sequences_exact':True,'target_template':True,'binder_template':False,'MSA':'query only','physical_chain_lengths':[164,164,164,80]},indent=2))
 def metrics(inputs,outputs,aux):
  pa=outputs['predicted_aligned_error']
  kwargs={k:pa[k] for k in ['logits','breaks']}
  group=jnp.concatenate([jnp.zeros(492,dtype=int),jnp.ones(80,dtype=int)])
  aux['binder_group_iptm']=confidence.predicted_tm_score(**kwargs,residue_weights=inputs['seq_mask'],asym_id=group,use_jnp=True)
  pair=[]
  for start in [0,164,328]:
   ix=jnp.concatenate([jnp.arange(start,start+164),jnp.arange(492,572)])
   pair.append(confidence.predicted_tm_score(logits=pa['logits'][ix[:,None],ix[None,:]],breaks=pa['breaks'],residue_weights=jnp.ones(244),asym_id=jnp.concatenate([jnp.zeros(164,dtype=int),jnp.ones(80,dtype=int)]),use_jnp=True))
  aux['binder_pair_iptm']=jnp.array(pair)
 model._callbacks['model']['post'].append(metrics)
 results=[]
 for item in json.loads((r/'queue.json').read_text()):
  seq=item['sequence']
  for mid in [0,1]:
   state('running',sequence_id=item['id'],model=mid+1,completed=len(results))
   start=time.monotonic()
   model.predict(seq=seq,models=[mid],num_models=1,sample_models=False,num_recycles=3,dropout=False,seed=42,verbose=False)
   aux=model.aux;pae=np.asarray(aux['pae']);pl=np.asarray(aux['plddt'])
   row={'sequence_id':item['id'],'model':mid+1,'elapsed_seconds':time.monotonic()-start,'log':{k:float(aux['log'][k]) for k in ['plddt','ptm','i_ptm','i_pae']},'binder_group_iptm':float(aux['binder_group_iptm']),'binder_pair_iptm':np.asarray(aux['binder_pair_iptm']).tolist(),'binder_pLDDT_0_to_100':float(pl[-80:].mean()*100),'target_to_binder_PAE_A':float(pae[:492,492:].mean()),'binder_to_target_PAE_A':float(pae[492:,:492].mean()),'accepted':False}
   model.save_pdb(str(r/(item['id']+f'_model{mid+1}.pdb')),get_best=False,aux=aux)
   np.savez_compressed(r/(item['id']+f'_model{mid+1}.npz'),pae_angstrom=pae,plddt_0_to_1=pl,atom_positions=np.asarray(aux['atom_positions']),atom_mask=np.asarray(aux['atom_mask']))
   results.append(row);(r/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(row),flush=True)
 state('complete',models=len(results),qualified_candidates=0)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

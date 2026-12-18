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
 seq=(r.parent/'sequence.txt').read_text().strip()
 model=mk_afdesign_model(protocol='binder',num_recycles=3,data_dir=str(base/'root/.cache/changjiang-cup-2026/af2-params'),use_multimer=False,use_initial_guess=False,use_initial_atom_pos=False)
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
 # Construct 128 homolog rows from the same target A3M; binder has query only.
 raw=(p/'runs/TL1A/of3-v6-crosscheck-20261118/target.a3m').read_text().splitlines()
 records=[];current=''
 for line in raw:
  if line.startswith('>'):
   if current:records.append(current)
   current=''
  elif line and not line.startswith('#'):current+=line.strip()
 if current:records.append(current)
 parsed=[]
 for sequence in records:
  aligned=[];deletion=[];insertions=0
  for aa in sequence:
   if aa.islower():insertions+=1
   elif aa=='.':continue
   else:aligned.append(aa);deletion.append(insertions);insertions=0
  assert len(aligned)==164
  parsed.append((''.join(aligned),deletion))
 assert parsed[0][0]==expected and len(parsed)>=128
 selected=np.linspace(0,len(parsed)-1,128,dtype=int);assert selected[0]==0 and len(set(selected))==128
 alphabet={a:i for i,a in enumerate(residue_constants.restypes)};alphabet.update(X=20,**{'-':21})
 matrix=[];deletions=[]
 for rowid,index in enumerate(selected):
  a,deletion=parsed[index]
  whole=a*3+(seq if rowid==0 else '-'*80)
  matrix.append([alphabet.get(aa,20) for aa in whole]);deletions.append(deletion*3+[0]*80)
 msa=np.array(matrix,dtype=np.int32);deletions=np.array(deletions,dtype=np.float32)
 onehot=np.eye(23,dtype=np.float32)[msa]
 feat=np.zeros((128,572,49),dtype=np.float32);feat[:,:,:23]=onehot;feat[:,:,25:48]=onehot
 feat[:,:,23]=(deletions>0);feat[:,:,24]=2/np.pi*np.arctan(deletions/3);feat[:,:,48]=feat[:,:,24]
 mask=np.ones((128,572),dtype=np.float32);mask[1:,492:]=0
 assert np.array_equal(msa[0,:164],msa[0,164:328]) and np.array_equal(msa[0,:164],msa[0,328:492])
 assert np.all(mask[1:,492:]==0) and np.all(mask[0]==1)
 assert ''.join(residue_constants.restypes[i] for i in msa[0,492:])==seq
 np.savez_compressed(r/'MSA-features.npz',msa=msa,deletions=deletions,msa_feat=feat,msa_mask=mask,selected_source_rows=selected)
 (r/'MSA-audit.json').write_text(json.dumps({'source_rows':len(parsed),'used_rows':128,'homomer_alignment':'same homolog repeated across identical target chains','binder':'query only; non-query positions masked','sequence_match':True,'deletion_matrix_included':True,'note':'128 rows from OF3 1024-row source; not a claim of identical preprocessing'},indent=2))
 def inject_msa(inputs):
  inputs['msa_feat']=jnp.asarray(feat);inputs['msa_mask']=jnp.asarray(mask);inputs['msa_row_mask']=jnp.ones(128)
 model._callbacks['model']['pre'].append(inject_msa)

 model._callbacks['model']['post'].append(metrics)
 results=[]
 for mid in [0,1]:
  state('running',model=mid+1)
  start=time.monotonic()
  model.predict(seq=seq,models=[mid],num_models=1,sample_models=False,num_recycles=3,dropout=False,seed=42,verbose=False)
  aux=model.aux;pae=np.asarray(aux['pae']);pl=np.asarray(aux['plddt'])
  row={'model':mid+1,'elapsed_seconds':time.monotonic()-start,'log':{k:float(aux['log'][k]) for k in ['plddt','ptm','i_ptm','i_pae']},'binder_group_iptm':float(aux['binder_group_iptm']),'binder_pair_iptm':np.asarray(aux['binder_pair_iptm']).tolist(),'binder_pLDDT_0_to_100':float(pl[-80:].mean()*100),'target_to_binder_PAE_A':float(pae[:492,492:].mean()),'binder_to_target_PAE_A':float(pae[492:,:492].mean()),'accepted':False}
  model.save_pdb(str(r/f'model{mid+1}.pdb'),get_best=False,aux=aux)
  np.savez_compressed(r/f'model{mid+1}.npz',pae_angstrom=pae,plddt_0_to_1=pl,atom_positions=np.asarray(aux['atom_positions']),atom_mask=np.asarray(aux['atom_mask']))
  results.append(row);(r/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(row),flush=True)
 state('complete',models=len(results),qualified_candidates=0)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

from pathlib import Path
import sys,os
r=Path(__file__).resolve().parent
sys.path.insert(0,str(r/'vendor'))
os.environ.setdefault('XLA_PYTHON_CLIENT_PREALLOCATE','false')
os.environ.setdefault('XLA_PYTHON_CLIENT_MEM_FRACTION','0.85')
os.environ.setdefault('TF_FORCE_UNIFIED_MEMORY','0')
os.environ.setdefault('TF_CPP_MIN_LOG_LEVEL','2')
import json,datetime,time,traceback,hashlib,pickle
import numpy as np
import tensorflow as tf
tf.config.set_visible_devices([], 'GPU')
from colabfold.batch import generate_input_feature,mk_mock_template
from colabfold.alphafold.models import load_models_and_params
from alphafold.common import protein,residue_constants,confidence
import jax
sid=sys.argv[1]
out=r/sid;out.mkdir(exist_ok=True)
def state(stage,**kw):
 (out/'status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 state('preparing')
 base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
 items=json.loads((r/'sequences.json').read_text());seq=items[sid]
 target=(r/'target.fasta').read_text().splitlines()[1].strip()
 msa=(r/'target.a3m').read_text()
 if os.environ.get('AF_MSA_MODE')=='query_only':msa=f'>target\n{target}\n'
 (out/'run-settings.json').write_text(json.dumps({'models':os.environ.get('AF_MODELS','1,2,3,4,5'),'MSA_mode':os.environ.get('AF_MSA_MODE','target_precomputed_1024'),'seed':42,'recycles':6,'templates':False},indent=2))
 assert len(target)==180 and len(seq)==80
 assert hashlib.sha256(msa.encode()).hexdigest()=='5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0'
 assert sum(x.startswith('>') for x in msa.splitlines())==1024
 L=len(seq);total=540+L
 features,_=generate_input_feature([target,seq],[3,1],[msa,f'>binder\n{seq}\n'],None,[mk_mock_template(target),mk_mock_template(seq)],True,'alphafold2_multimer_v3',508)
 assert ''.join(residue_constants.restypes_with_x[int(x)] for x in features['aatype'])==target*3+seq
 assert [int((features['asym_id']==i).sum()) for i in [1,2,3,4]]==[180,180,180,L]
 assert np.array_equal(features['entity_id'],np.repeat([1,1,1,2],[180,180,180,L]))
 assert not np.any(features['template_all_atom_mask'])
 a={'id':sid,'sequence':seq,'target_sequence':target,'lengths':[180,180,180,L],'MSA_input_rows':sum(x.startswith('>') for x in msa.splitlines()),'MSA_merged_shape':list(features['msa'].shape),'MSA_masked_rows_by_chain':[int(np.sum(np.any(features['msa_mask'][:,start:end]>0,axis=1))) for start,end in [(0,180),(180,360),(360,540),(540,total)]],'template_atom_mask_sum':float(features['template_all_atom_mask'].sum()),'pipeline':'unmodified ColabFold 1.5.5 generate_input_feature/process_multimer_features; alphafold-colabfold 2.3.6 native model preprocessing','target_cardinality':3,'binder_cardinality':1,'target_binder_pairing':'query-only; no fabricated homolog pairing','asym_id':features['asym_id'].tolist(),'entity_id':features['entity_id'].tolist(),'msa_sha256':hashlib.sha256(msa.encode()).hexdigest(),'shapes':{k:list(v.shape) for k,v in features.items() if hasattr(v,'shape')}}
 (out/'input-audit.json').write_text(json.dumps(a,indent=2))
 with (out/'features.pkl').open('wb') as f:pickle.dump(features,f)
 numeric={k:v for k,v in features.items() if isinstance(v,np.ndarray) and v.dtype.kind in 'biuf'}
 state('loading_models',jax_devices=[str(x) for x in jax.devices()])
 models=load_models_and_params(num_models=len(os.environ.get('AF_MODELS','1,2,3,4,5').split(',')),use_templates=False,num_recycles=6,recycle_early_stop_tolerance=0.0,num_ensemble=1,model_order=[int(x) for x in os.environ.get('AF_MODELS','1,2,3,4,5').split(',')],model_type='alphafold2_multimer_v3',data_dir=r/'weights',stop_at_score=100.0,rank_by='multimer',max_seq=508,max_extra_seq=2048,use_cluster_profile=True,use_bfloat16=True,use_dropout=False,save_all=False)
 results=json.loads((out/'results.json').read_text()) if (out/'results.json').exists() else []
 for name,runner,params in models:
  if any(x['model']==name for x in results):continue
  runner.params=params;start=time.monotonic()
  def callback(res,recycle):
   state('running',model=name,recycle=int(recycle),global_iptm=float(res['iptm']),binder_plddt=float(np.mean(res['plddt'][540:])))
   print(json.dumps({'model':name,'recycle':int(recycle),'global_iptm':float(res['iptm']),'binder_plddt':float(np.mean(res['plddt'][540:]))}),flush=True)
  pred,recycles=runner.predict(numeric,random_seed=42,callback=callback)
  probs=np.asarray(pred['aligned_confidence_probs'],dtype=np.float32)
  logits=np.log(np.maximum(probs,1e-30))
  h=runner.config.model.heads.predicted_aligned_error
  breaks=np.linspace(0,float(h.max_error_bin),int(h.num_bins)-1,dtype=np.float32)
  def ip(indices,asym):
   return float(confidence.predicted_tm_score(logits=logits[np.ix_(indices,indices)],breaks=breaks,residue_weights=np.ones(len(indices)),asym_id=np.array(asym)))
  reconstructed=ip(np.arange(total),features['asym_id'])
  assert abs(reconstructed-float(pred['iptm']))<0.002,(reconstructed,float(pred['iptm']))
  pair=[ip(np.r_[np.arange(s,s+180),np.arange(540,total)],np.r_[np.ones(180),np.full(L,2)]) for s in [0,180,360]]
  group=ip(np.arange(total),np.r_[np.ones(540),np.full(L,2)])
  pae=np.asarray(pred['predicted_aligned_error'],dtype=np.float32);pl=np.asarray(pred['plddt'],dtype=np.float32)
  pos=np.asarray(pred['structure_module']['final_atom_positions']);mask=np.asarray(pred['structure_module']['final_atom_mask'])
  row={'id':sid,'model':name,'seed':42,'recycles':int(recycles),'seconds':time.monotonic()-start,'global_iptm':float(pred['iptm']),'binder_group_iptm':group,'binder_pair_iptm':pair,'binder_pLDDT':float(pl[540:].mean()),'target_pLDDT':float(pl[:540].mean()),'binder_length':L,'target_to_binder_PAE_A':float(pae[:540,540:].mean()),'binder_to_target_PAE_A':float(pae[540:,:540].mean()),'reconstructed_global_iptm':reconstructed,'qualified':None,'qualification_status':'not_assessed'}
  pdb=protein.from_prediction(features=features,result=pred,b_factors=pl[:,None]*mask,remove_leading_feature_dimension=False)
  (out/(name+'.pdb')).write_text(protein.to_pdb(pdb))
  np.savez_compressed(out/(name+'.npz'),pae_angstrom=pae,plddt=pl,atom_positions=pos,atom_mask=mask,aligned_confidence_probs=probs.astype(np.float16),breaks=breaks)
  results.append(row);(out/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(row),flush=True)
 state('complete',models=len(results),qualified_candidates=None,qualification_status='not_assessed')
except BaseException as e:
 state('failed',error=str(e),traceback=traceback.format_exc());raise

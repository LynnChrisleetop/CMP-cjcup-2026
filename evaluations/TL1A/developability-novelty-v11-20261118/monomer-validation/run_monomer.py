from pathlib import Path
import os,sys,json,time,datetime,traceback
r=Path(__file__).resolve().parent;sys.path.insert(0,str(r/'vendor'))
import numpy as np,tensorflow as tf
tf.config.set_visible_devices([],'GPU')
from colabfold.batch import generate_input_feature,mk_mock_template
from colabfold.alphafold.models import load_models_and_params
from alphafold.common import protein
sid=sys.argv[1];out=r/sid;out.mkdir(exist_ok=True)
def state(s,**kw):(out/'status.json').write_text(json.dumps({'stage':s,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 seq=json.loads((r/'sequences.json').read_text())[sid];state('preparing')
 feature,_=generate_input_feature([seq],[1],[f'>query\n{seq}\n'],None,[mk_mock_template(seq)],False,'alphafold2_ptm',128)
 assert not np.any(feature['template_all_atom_masks']) if 'template_all_atom_masks' in feature else not np.any(feature['template_all_atom_mask'])
 (out/'input-audit.json').write_text(json.dumps({'sequence':seq,'length':len(seq),'MSA':'single query only','template':False,'initial_coordinates':False,'models':[1,3],'seed':42,'recycles':6,'purpose':'Independent monomer folding proxy, not thermal stability or official complex selection'},indent=2))
 models=load_models_and_params(num_models=2,use_templates=False,num_recycles=6,recycle_early_stop_tolerance=0.,num_ensemble=1,model_order=[1,3],model_type='alphafold2_ptm',data_dir=r/'weights',stop_at_score=100.,rank_by='plddt',max_seq=128,max_extra_seq=128,use_cluster_profile=True,use_bfloat16=True,use_dropout=False,save_all=False)
 results=[]
 for name,runner,params in models:
  runner.params=params;state('running',model=name);start=time.monotonic()
  feat=runner.process_features(feature,random_seed=42)
  n=feat['aatype'].shape[0];feat['asym_id']=np.tile(feature['asym_id'],n).reshape(n,-1)
  pred,recycles=runner.predict(feat,random_seed=42)
  pl=np.asarray(pred['plddt'],dtype=float);mask=np.asarray(pred['structure_module']['final_atom_mask'])
  obj=protein.from_prediction(features=feat,result=pred,b_factors=pl[:,None]*mask,remove_leading_feature_dimension=True)
  (out/(name+'.pdb')).write_text(protein.to_pdb(obj));np.savez_compressed(out/(name+'.npz'),plddt=pl,pae_angstrom=np.asarray(pred['predicted_aligned_error']))
  row={'id':sid,'model':name,'seed':42,'recycles':int(recycles),'pLDDT':float(pl.mean()),'loop2_pLDDT':float(pl[51:58].mean()),'ptm':float(pred['ptm']),'seconds':time.monotonic()-start};results.append(row)
  (out/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(row),flush=True)
 state('complete',models=len(results))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

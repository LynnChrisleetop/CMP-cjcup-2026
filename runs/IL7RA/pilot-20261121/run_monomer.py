from pathlib import Path
import os,sys,json,time,datetime,traceback
r=Path(__file__).resolve().parent;root=r/'fold-screen';root.mkdir(exist_ok=True);shard=int(sys.argv[1])
os.environ.update(CUDA_VISIBLE_DEVICES=str(shard),XLA_PYTHON_CLIENT_PREALLOCATE='false',XLA_PYTHON_CLIENT_MEM_FRACTION='0.70',TF_FORCE_UNIFIED_MEMORY='0',TF_CPP_MIN_LOG_LEVEL='2')
sys.path.insert(0,str(Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/af2-beta-v15-20261119/vendor')))
import numpy as np,tensorflow as tf
tf.config.set_visible_devices([],'GPU')
from colabfold.batch import generate_input_feature,mk_mock_template
from colabfold.alphafold.models import load_models_and_params
from alphafold.common import protein
from Bio.PDB import PDBParser
def status(stage,**kw):(root/f'status-{shard}.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 selected=json.loads((r/'fold-screen-selection.json').read_text());seqs={x['id']:x['sequence'] for x in selected};designs={x['id']:x['backbone'] for x in selected}
 items=list(seqs.items())[shard::2]
 status('loading_models',cases=len(items))
 models=load_models_and_params(num_models=2,use_templates=False,num_recycles=6,recycle_early_stop_tolerance=0.,num_ensemble=1,model_order=[1,3],model_type='alphafold2_ptm',data_dir=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/af2-beta-v15-20261119/weights'),stop_at_score=100.,rank_by='plddt',max_seq=128,max_extra_seq=128,use_cluster_profile=True,use_bfloat16=True,use_dropout=False,save_all=False)
 parser=PDBParser(QUIET=True);rows=[]
 for name,runner,params in models:
  runner.params=params
  for sid,seq in items:
   out=root/sid;out.mkdir(exist_ok=True);statefile=out/(name+'.json')
   if statefile.exists():rows.append(json.loads(statefile.read_text()));continue
   status('running',id=sid,model=name)
   feature,_=generate_input_feature([seq],[1],[f'>query\n{seq}\n'],None,[mk_mock_template(seq)],False,'alphafold2_ptm',128)
   assert not np.any(feature.get('template_all_atom_masks',feature.get('template_all_atom_mask')))
   feat=runner.process_features(feature,random_seed=42);n=feat['aatype'].shape[0];feat['asym_id']=np.tile(feature['asym_id'],n).reshape(n,-1)
   start=time.monotonic();pred,recycles=runner.predict(feat,random_seed=42)
   pl=np.asarray(pred['plddt'],dtype=float);mask=np.asarray(pred['structure_module']['final_atom_mask'])
   obj=protein.from_prediction(features=feat,result=pred,b_factors=pl[:,None]*mask,remove_leading_feature_dimension=True)
   (out/(name+'.pdb')).write_text(protein.to_pdb(obj));np.savez_compressed(out/(name+'.npz'),plddt=pl,pae_angstrom=np.asarray(pred['predicted_aligned_error']))
   rms=None
   if sid in designs:
    ref=np.array([x['CA'].coord for x in parser.get_structure('d',designs[sid])[0]['D']])
    xyz=np.array([res['CA'].coord for ch in parser.get_structure('x',out/(name+'.pdb'))[0] for res in ch])
    xx=xyz-xyz.mean(0);yy=ref-ref.mean(0);u,s,vt=np.linalg.svd(xx.T@yy);d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);rms=float(np.sqrt(np.mean(np.sum((xx@u@d@vt-yy)**2,axis=1))))
   row={'id':sid,'model':name,'seed':42,'recycles':int(recycles),'pLDDT':float(pl.mean()),'ptm':float(pred['ptm']),'seconds':time.monotonic()-start,'CA_RMSD_to_design_A':rms,'MSA':'single query only','templates':False,'initial_coordinates':False}
   statefile.write_text(json.dumps(row,indent=2));rows.append(row);(root/f'results-{shard}.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
 status('complete',structures=len(rows),cases=len(items))
except BaseException as e:status('failed',error=str(e),traceback=traceback.format_exc());raise

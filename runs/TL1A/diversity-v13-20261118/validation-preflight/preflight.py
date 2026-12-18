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
 assert len(target)==180 and 40<=len(seq)<=100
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
 state('feature_preflight_passed',binder_length=L,total_length=total,msa_rows=a['MSA_input_rows'])
except BaseException as e:
 state('failed',error=str(e),traceback=traceback.format_exc());raise

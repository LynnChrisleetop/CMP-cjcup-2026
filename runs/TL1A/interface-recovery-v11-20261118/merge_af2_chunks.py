from pathlib import Path
import json,pickle,shutil,datetime,hashlib
import numpy as np
r=Path(__file__).resolve().parent;af=r.parent/'af2-standard-msa-v11-20261118';sid='d20_v11_05';dest=af/sid;extra=af/'extra-models-v11_05'/sid
assert json.loads((dest/'status.json').read_text())['stage']=='complete'
assert json.loads((extra/'status.json').read_text())['stage']=='complete'
if (dest/'chunk-merge.json').exists():print('already merged');raise SystemExit(0)
a=pickle.loads((dest/'features.pkl').read_bytes());b=pickle.loads((extra/'features.pkl').read_bytes())
assert set(a)==set(b)
for k in a:
 if isinstance(a[k],np.ndarray):assert np.array_equal(a[k],b[k]),k
 else:assert a[k]==b[k],k
for key in ['sequence','target_sequence','MSA_input_rows','msa_sha256','lengths','template_atom_mask_sum']:
 assert json.loads((dest/'input-audit.json').read_text())[key]==json.loads((extra/'input-audit.json').read_text())[key],key
one=json.loads((dest/'results.json').read_text());two=json.loads((extra/'results.json').read_text())
assert {x['model'] for x in one}=={'model_1','model_3'}
assert {x['model'] for x in two}=={'model_2','model_4','model_5'}
for x in two:
 for ext in ['.npz','.pdb']:
  f=dest/(x['model']+ext);assert not f.exists();shutil.copy2(extra/f.name,f)
for name in ['results.json','status.json','run-settings.json']:shutil.copy2(dest/name,dest/('screen-'+name))
combined=sorted(one+two,key=lambda x:x['model'])
(dest/'results.json').write_text(json.dumps(combined,indent=2))
settings=json.loads((dest/'run-settings.json').read_text());settings.update(models='1,2,3,4,5',execution_chunks=[{'models':[1,3],'path':str(dest)},{'models':[2,4,5],'path':str(extra)}],input_features_identical=True)
(dest/'run-settings.json').write_text(json.dumps(settings,indent=2))
record={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'input_features_exactly_equal':True,'input_feature_keys_checked':len(a),'models':[1,2,3,4,5],'sequence_unchanged':True,'extra_source':str(extra)}
(dest/'chunk-merge.json').write_text(json.dumps(record,indent=2))
(dest/'status.json').write_text(json.dumps({'stage':'complete','models':5,'qualified_candidates':0,**record},indent=2))
print(json.dumps(record))

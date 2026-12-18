from pathlib import Path
import json,pickle,numpy as np
r=Path(__file__).resolve().parent;b=r.parent;rows=[]
for dirname in ['af2-beta-v15-20261119','af2-beta-rescue-v15-20261119']:
 for p in (b/dirname).glob('*/features.pkl'):
  with p.open('rb') as f:x=pickle.load(f)
  msa=x['msa'];binder=msa[:,540:];present=np.any(binder!=21,axis=1)
  unique=np.unique(binder[present],axis=0)
  assert unique.shape[0]==1,(p,unique.shape)
  assert np.array_equal(unique[0],msa[0,540:])
  rows.append({'id':p.parent.name,'MSA_merged_shape':list(msa.shape),'binder_rows_with_non_gap_symbols':int(present.sum()),'binder_unique_non_gap_rows':int(len(unique)),'binder_only_query_confirmed':True,'all_gap_padding_rows_are_not_homologs':True,'target_rows_with_non_gap_symbols':[int(np.any(msa[:,s:s+180]!=21,axis=1).sum()) for s in [0,180,360]]})
(r/'AF2-effective-MSA-audit.json').write_text(json.dumps(rows,indent=2))
print(json.dumps(rows[:1],indent=2));print('validated',len(rows),'cases')

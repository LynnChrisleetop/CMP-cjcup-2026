from pathlib import Path
import json,runpy,contextlib,os,itertools
import numpy as np
r=Path(__file__).resolve().parent
ns={'__file__':str(r/'review_loop_structures.py')};exec((r/'review_loop_structures.py').read_text().split('items=json.loads')[0],ns)
cif,ca,fit=ns['cif'],ns['ca'],ns['fit'];root=r.parent;out=[]
names={'d20_v8_03':['of3-design2_0-interface-v8-20261118','of3-design2_0-v8-confirm-20261118'],'d20_v9_02':['of3-design2_0-stability-v9-20261118','of3-design2_0-v9-confirm-20261118']}
for sid in ['d20_v10_01','d20_v10_02','d20_v10_03','d20_v10_04']:names[sid]=['of3-design2_0-loop2-v10-20261118']+(['of3-design2_0-loop2-v10-confirm-20261118'] if sid in ['d20_v10_02','d20_v10_04'] else [])
names['d20_v10_05']=['of3-design2_0-loop2-v10-followup-20261118','of3-design2_0-loop2-v10-followup-confirm-20261118']
outside=np.r_[0:51,58:80]
for sid,folders in names.items():
 models=[]
 for folder in folders:
  f=root/folder/(sid+'.manifest.json')
  if not f.exists():continue
  m=json.loads(f.read_text())
  for sample in m['samples']:models.append((sample['seed'],ca(cif(Path(m['output_dir'])/sample['structure']),'D')))
 pairs=[]
 for (sa,a),(sb,b) in itertools.combinations(models,2):
  rot,t,core=fit(a[outside],b[outside]);loop=float(np.sqrt(np.mean(np.sum((a[51:58]@rot+t-b[51:58])**2,axis=1))))
  pairs.append({'seeds':[sa,sb],'outside_loop_RMSD_A':core,'loop_RMSD_A':loop})
 out.append({'id':sid,'seed_count':len(models),'pairs':pairs,'max_loop_RMSD_A':max([x['loop_RMSD_A'] for x in pairs],default=None)})
(r/'OF3-loop-convergence.json').write_text(json.dumps(out,indent=2))
for x in out:print(x['id'],x['seed_count'],x['max_loop_RMSD_A'])

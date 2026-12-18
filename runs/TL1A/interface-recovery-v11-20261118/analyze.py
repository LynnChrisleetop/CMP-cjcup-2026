from pathlib import Path
import json,csv,itertools,statistics as st
import numpy as np
from scipy.spatial import cKDTree
r=Path(__file__).resolve().parent;root=r.parent;af=root/'af2-standard-msa-v11-20261118'
ns={'__file__':str(root/'loop2-opt-v10-20261118/review_loop_structures.py')}
exec(Path(ns['__file__']).read_text().split('items=json.loads')[0],ns)
cif,pdb,ca,fit=ns['cif'],ns['pdb'],ns['ca'],ns['fit']
controls=json.loads((r/'controls.json').read_text());new=json.loads((r/'selection.json').read_text());ids=list(controls)+[x['id'] for x in new]
folders={
'd20_v8_03':['of3-design2_0-interface-v8-20261118','of3-design2_0-v8-confirm-20261118'],
'd20_v9_02':['of3-design2_0-stability-v9-20261118','of3-design2_0-v9-confirm-20261118'],
'd20_v10_02':['of3-design2_0-loop2-v10-20261118','of3-design2_0-loop2-v10-confirm-20261118'],
'd20_v10_04':['of3-design2_0-loop2-v10-20261118','of3-design2_0-loop2-v10-confirm-20261118'],
'd20_v10_05':['of3-design2_0-loop2-v10-followup-20261118','of3-design2_0-loop2-v10-followup-confirm-20261118']}
for item in new:folders[item['id']]=['of3-design2_0-interface-v11-single-20261118' if item['id'] in ['d20_v11_04','d20_v11_05'] else 'of3-design2_0-interface-v11-20261118']
for sid in ['d20_v11_06','d20_v11_07']:folders[sid]=['of3-design2_0-interface-v11-position57-20261118']
for sid in ['d20_v10_05','d20_v11_05']:folders[sid].append('of3-design2_0-interface-v11-holdout-20261118')
for sid in ['d20_v10_05','d20_v11_06']:folders[sid].append('of3-design2_0-interface-v11-Q-confirm-20261118')
folders['d20_v11_07'].append('of3-design2_0-interface-v11-R-confirm-20261118')
outside=np.r_[0:51,58:80];ofmodels={};afrows=[];ofrows=[];geometry=[];convergence=[];summary=[]
def geom(at):
 b={k:v for k,v in at.items() if k[0]=='D'};ta=np.array([v for k,v in at.items() if k[0]!='D'])
 tree=cKDTree(ta);near=tree.query_ball_point(np.array(list(b.values())),1.5)
 cn=[float(np.linalg.norm(at[('D',i,'C')]-at[('D',i+1,'N')])) for i in range(51,59)]
 return {'loop_CN_lengths_A':cn,'loop_bad_CN_count':sum(not 1.15<x<1.5 for x in cn),'interchain_heavy_pairs_under1_5A':sum(map(len,near))}
def loopfit(a,b):
 rot,t,core=fit(a[outside],b[outside])
 return {'outside_loop_RMSD_A':core,'loop_RMSD_A':float(np.sqrt(np.mean(np.sum((a[51:58]@rot+t-b[51:58])**2,axis=1))))}
for sid in ids:
 ofmodels[sid]=[]
 for folder in folders[sid]:
  mf=root/folder/(sid+'.manifest.json')
  if not mf.exists():continue
  m=json.loads(mf.read_text());p=Path(m['output_dir'])
  for sample in m['samples']:
   conf=json.loads((p/sample['confidence']).read_text());mp=json.loads((p/sample['mapping']).read_text());su=json.loads((p/sample['summary']).read_text())
   inds=sorted((x['residue_number'],x['atom_index']) for x in mp['atoms'] if x['chain_id']=='D' and x['atom_name']=='CA')
   assert [i for i,_ in inds]==list(range(1,81))
   pl=np.array([conf['plddt'][i] for _,i in inds]);pae=np.array(conf['pae'])
   bt=[x['token_index'] for x in mp['tokens'] if x['chain_id']=='D'];tt=[x['token_index'] for x in mp['tokens'] if x['chain_id'] in 'ABC']
   row={'id':sid,'seed':sample['seed'],'binder_pLDDT':float(pl.mean()),'loop2_pLDDT':float(pl[51:58].mean()),'helix3_pLDDT':float(pl[58:].mean()),'interface_half_pLDDT':float(pl[:51].mean()),'binder_pair_iPTM':max(v for k,v in su['chain_pair_iptm'].items() if 'D' in k),'target_to_binder_PAE':float(pae[np.ix_(tt,bt)].mean()),'binder_to_target_PAE':float(pae[np.ix_(bt,tt)].mean())}
   ofrows.append(row);at=cif(p/sample['structure']);ofmodels[sid].append((sample['seed'],at))
   geometry.append({'id':sid,'engine':'OF3','seed':sample['seed'],**geom(at)})
 f=af/sid/'results.json'
 if f.exists():
  for x in json.loads(f.read_text()):
   z=np.load(af/sid/(x['model']+'.npz'));pl=z['plddt'][492:]
   afrows.append({'id':sid,'model':x['model'],'seed':x['seed'],'binder_pLDDT':float(pl.mean()),'loop2_pLDDT':float(pl[51:58].mean()),'helix3_pLDDT':float(pl[58:].mean()),'interface_half_pLDDT':float(pl[:51].mean()),'binder_pair_iPTM':max(x['binder_pair_iptm'])})
   at=pdb(af/sid/(x['model']+'.pdb'))
   cross=[{'OF3_seed':seed,**loopfit(ca(at,'D'),ca(ref,'D'))} for seed,ref in ofmodels[sid]]
   geometry.append({'id':sid,'engine':'AF2','model':x['model'],**geom(at),'AF2_OF3_loop_comparisons':cross})
 pairs=[{'seeds':[sa,sb],**loopfit(ca(a,'D'),ca(b,'D'))} for (sa,a),(sb,b) in itertools.combinations(ofmodels[sid],2)]
 convergence.append({'id':sid,'seed_count':len(ofmodels[sid]),'pairs':pairs,'max_loop_RMSD_A':max([x['loop_RMSD_A'] for x in pairs],default=None)})
 row={'id':sid}
 for eng,allrows in [('AF2',afrows),('OF3',ofrows)]:
  rr=[x for x in allrows if x['id']==sid];row[eng+'_count']=len(rr)
  if rr:
   for k in ['binder_pLDDT','loop2_pLDDT','helix3_pLDDT','interface_half_pLDDT','binder_pair_iPTM']:
    for stat,fn in [('min',min),('mean',st.mean),('max',max)]:row[eng+'_'+k+'_'+stat]=fn(x[k] for x in rr)
 values=[c['loop_RMSD_A'] for x in geometry if x['id']==sid and x['engine']=='AF2' for c in x['AF2_OF3_loop_comparisons']]
 if values:row.update(cross_loop_RMSD_min=min(values),cross_loop_RMSD_median=st.median(values),cross_loop_RMSD_max=max(values))
 summary.append(row)
changes=[]
for x in ofrows:
 if x['id'] not in [n['id'] for n in new]:continue
 parent=next(y for y in ofrows if y['id']=='d20_v10_05' and y['seed']==x['seed'])
 changes.append({'id':x['id'],'seed':x['seed'],**{k:x[k]-parent[k] for k in ['binder_pLDDT','loop2_pLDDT','helix3_pLDDT','interface_half_pLDDT','binder_pair_iPTM','target_to_binder_PAE','binder_to_target_PAE']}})
result={'AF2':afrows,'OF3':ofrows,'OF3_matched_changes':changes,'summary':summary}
(r/'screen-summary.json').write_text(json.dumps(result,indent=2))
(r/'loop-geometry-review.json').write_text(json.dumps(geometry,indent=2))
(r/'OF3-loop-convergence.json').write_text(json.dumps(convergence,indent=2))
for name,rows in [('AF2-decision-table',afrows),('OF3-decision-table',ofrows),('candidate-summary',summary)]:
 if rows:
  fields=list(dict.fromkeys(k for row in rows for k in row))
  with (r/(name+'.csv')).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
for x in summary:
 if x['id'] in [n['id'] for n in new]:
  print(x['id'],{k:round(v,3) if isinstance(v,float) else v for k,v in x.items() if k.endswith(('count','mean')) or k.startswith('cross_')})

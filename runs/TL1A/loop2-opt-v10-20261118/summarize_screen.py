from pathlib import Path
import json,csv
import numpy as np
r=Path(__file__).resolve().parent;root=r.parent;af=root/'af2-standard-msa-v10-loop2-20261118'
items=json.loads((r/'selection.json').read_text());parents={x['id']:x['parent'] for x in items}
afrows=[]
for sid in ['d20_v8_03','d20_v9_02']+list(parents):
 f=af/sid/'results.json'
 if not f.exists():continue
 for x in json.loads(f.read_text()):
  z=np.load(af/sid/(x['model']+'.npz'));pl=z['plddt'][492:]
  afrows.append({'id':sid,'model':x['model'],'seed':x['seed'],'binder_pLDDT':float(pl.mean()),'loop2_pLDDT':float(pl[51:58].mean()),'helix3_pLDDT':float(pl[58:].mean()),'binder_pair_iPTM':max(x['binder_pair_iptm']),'binder_group_iPTM':x['binder_group_iptm']})
ofrows=[]
sources=[('d20_v8_03',root/'of3-design2_0-interface-v8-20261118'),('d20_v9_02',root/'of3-design2_0-stability-v9-20261118')]+[(sid,root/('of3-design2_0-loop2-v10-followup-20261118' if sid=='d20_v10_05' else 'of3-design2_0-loop2-v10-20261118')) for sid in parents]
sources += [('d20_v8_03',root/'of3-design2_0-v8-confirm-20261118'),('d20_v9_02',root/'of3-design2_0-v9-confirm-20261118')]+[(sid,root/'of3-design2_0-loop2-v10-confirm-20261118') for sid in ['d20_v10_02','d20_v10_04']]
sources += [('d20_v10_05',root/'of3-design2_0-loop2-v10-followup-confirm-20261118')]
for sid,folder in sources:
 f=folder/(sid+'.manifest.json')
 if not f.exists():continue
 manifest=json.loads(f.read_text());reviews=json.loads((folder/'review.json').read_text()) if (folder/'review.json').exists() else []
 for sample in manifest['samples']:
  review=next((x for x in reviews if x['sequence_id']==sid and x['seed']==sample['seed']),None)
  if review is None:continue
  loc=Path(manifest['output_dir']);conf=json.loads((loc/sample['confidence']).read_text());mapping=json.loads((loc/sample['mapping']).read_text())
  indices=sorted([(x['residue_number'],x['atom_index']) for x in mapping['atoms'] if x['chain_id']=='D' and x['atom_name']=='CA'])
  assert [x[0] for x in indices]==list(range(1,81))
  pl=np.array([conf['plddt'][i] for _,i in indices])
  ofrows.append({'id':sid,'seed':sample['seed'],'binder_pLDDT':float(pl.mean()),'loop2_pLDDT':float(pl[51:58].mean()),'helix3_pLDDT':float(pl[58:].mean()),'binder_pair_iPTM':max(review['binder_chain_pair_iptm'].values())})
delta=[]
for row in afrows:
 if row['id'] not in parents:continue
 parent=next(x for x in afrows if x['id']==parents[row['id']] and x['model']==row['model'] and x['seed']==row['seed'])
 delta.append({'id':row['id'],'parent':parent['id'],'model':row['model'],**{k:row[k]-parent[k] for k in ['binder_pLDDT','loop2_pLDDT','helix3_pLDDT','binder_pair_iPTM']}})
out={'AF2':afrows,'OF3':ofrows,'AF2_matched_changes':delta}
(r/'screen-summary.json').write_text(json.dumps(out,indent=2))
for name,rows in [('AF2',afrows),('OF3',ofrows)]:
 if rows:
  with (r/(name+'-decision-table.csv')).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for x in ofrows:
 if x['id'] in parents:print('OF3',x)
for x in delta:print('AF2_delta',x)

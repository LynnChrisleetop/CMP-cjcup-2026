from pathlib import Path
import json,csv,hashlib,datetime
import numpy as np
r=Path(__file__).resolve().parent;root=r.parent
rows=[]
sources=['of3-boltzgen-v7-validation-20261118','of3-design2_0-interface-v8-20261118','of3-design2_0-v8-confirm-20261118','of3-design2_0-singleE14K-20261118']
for source in sources:
 for x in json.loads((root/source/'review.json').read_text()):
  sid=x['sequence_id']
  if source.startswith('of3-boltzgen') and sid!='bg7_design_2_0':continue
  rows.append({'id':sid,'seed':x['seed'],'binder_pair_iptm':max(x['binder_chain_pair_iptm'].values()),'binder_plddt':x['CA_mean_plddt']['D'],'target_to_binder_PAE_A':x['PAE_target_to_binder_mean_A'],'binder_to_target_PAE_A':x['PAE_binder_to_target_mean_A'],'source':source})
with (r/'OF3-comparison.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
af=json.loads((r/'af2_multimer_physical4/results.json').read_text())
bz={}
for path in [root/'design2_0-model-audit-20261118/boltz2_parent/inputs/fold_out_npz',r/'boltz2_top2/inputs/fold_out_npz']:
 for f in path.glob('*.npz'):
  z=np.load(f);bz[f.stem]={k:z[k].tolist() for k in z.files if any(t in k for t in ['iptm','ipsae','interaction_pae','design_ptm','min_design_to_target_pae'])}
(r/'Boltz2-comparison.json').write_text(json.dumps(bz,indent=2))
selected=json.loads((r/'selection.json').read_text())
summary={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'primary_lead':'d20_v8_03','secondary_lead':'d20_v8_04','qualified_candidates':0,'reason':'OF3 improvement reproducible, but AF2/Boltz2 do not yet give cross-model interface support. No experimental affinity claim.','OF3':rows,'AF2':af,'Boltz2':bz,'variants':selected,'geometry_refinement':json.loads((r/'refine_v8_03/sidechain-refinement.json').read_text())}
(r/'completion-review.json').write_text(json.dumps(summary,indent=2))
print('OF3 summary')
for sid in sorted(set(x['id'] for x in rows)):
 rr=[x for x in rows if x['id']==sid];print(sid,len(rr),min(x['binder_pair_iptm'] for x in rr),max(x['binder_pair_iptm'] for x in rr))
print('BOLTZ2',json.dumps(bz))
print('AF2 top2',json.dumps([x for x in af if x['sequence_id'] in ['d20_v8_03','d20_v8_04']]))

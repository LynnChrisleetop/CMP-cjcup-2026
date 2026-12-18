from pathlib import Path
import json,csv,statistics,hashlib,datetime
r=Path(__file__).resolve().parent
groups={};rows=[]
for sid in ['parent','d20_v8_03','d20_v9_01','d20_v9_02','d20_v8_03_queryonly']:
 f=r/sid/'results.json'
 if not f.exists():continue
 rr=json.loads(f.read_text())
 for x in rr:
  rows.append({'id':sid,'model':x['model'],'seed':x['seed'],'binder_pair_iPTM_max':max(x['binder_pair_iptm']),'binder_group_iPTM':x['binder_group_iptm'],'binder_pLDDT':x['binder_pLDDT'],'target_pLDDT':x['target_pLDDT'],'PAE_target_to_binder_A':x['target_to_binder_PAE_A'],'PAE_binder_to_target_A':x['binder_to_target_PAE_A']})
 groups[sid]={'models':len(rr),'binder_pair_iPTM_range':[min(max(x['binder_pair_iptm']) for x in rr),max(max(x['binder_pair_iptm']) for x in rr)],'mean_binder_pLDDT':statistics.mean(x['binder_pLDDT'] for x in rr),'binder_pLDDT_range':[min(x['binder_pLDDT'] for x in rr),max(x['binder_pLDDT'] for x in rr)],'models_binder_pLDDT_ge80':sum(x['binder_pLDDT']>=80 for x in rr),'state':json.loads((r/sid/'status.json').read_text())['stage']}
with (r/'decision-table.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
of3=json.loads((r.parent/'of3-design2_0-stability-v9-20261118/review.json').read_text())
(r/'comparison-summary.json').write_text(json.dumps({'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'AF2':groups,'OF3_new_variants':of3,'metrics_note':'iPTM is reported for binder chain pairs, separately from target-trimer-dominated global iPTM; pLDDT is 0..100; PAE in Angstroms.','full_qualification':'Not inferred from confidence alone; existing filters preserved.'},indent=2))
for k,v in groups.items():print(k,json.dumps(v))

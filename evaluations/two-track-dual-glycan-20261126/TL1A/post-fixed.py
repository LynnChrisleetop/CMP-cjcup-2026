import importlib.util,json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
work=here/'fixed-backbone'
old=here.parents[1]/'two-track-protocol-scaffold-20261125/TL1A/rfd3'
sys.path.insert(0,str(old))
spec=importlib.util.spec_from_file_location('fixed_backbone_contacts',old/'diagnose_dual_complex.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.HERE=work
proposals={x['id']:x for x in m.read('ledger-proposals.json')}
decisions=m.read('decisions.json')
observations=m.read('observations.json') if (work/'observations.json').is_file() else []
results=[]
for obs in observations:
 result=m.measure(proposals[obs['candidate']],obs)
 result['disposition']='preserve_for_followup' if obs['remaining_lanes'] else 'stop_for_preregistered_gate'
 results.append(result)
(work/'dual-motif-full-reproduction.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
decisions['screen_seed']=69
(work/'decisions.json').write_text(json.dumps(decisions,indent=2)+'\n')
print('saved per-pair audits',len(results))

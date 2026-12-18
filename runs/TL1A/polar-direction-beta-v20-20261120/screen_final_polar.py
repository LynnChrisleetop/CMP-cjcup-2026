
from pathlib import Path
import json
from polar_utils import evaluate
r=Path(__file__).resolve().parent;cases={x['case_id']:x for x in json.loads((r/'cases.json').read_text())}
passed=[x for x in json.loads((r/'fold-screen-summary.json').read_text()) if x['fold_gate_pass']]
out=r/'final-polar-review';out.mkdir(exist_ok=True);cache={};rows=[]
for x in passed:
 case=cases[x['case_id']]
 if case['id'] not in cache:cache[case['id']]=evaluate(case['base_pdb'],case['sequence'],case['requested_polar_sites'],out/(case['id']+'_parent.pdb'))
 m=evaluate(x['backbone'],x['sequence'],case['requested_polar_sites'],out/(x['id']+'.pdb'));b=cache[case['id']]
 reasons=[]
 if m['matched_requested_sites']!=2:reasons.append('requested polar pair not retained')
 if m['strong_interface_hbond_count']<b['strong_interface_hbond_count']+1:reasons.append('strong Hbond count not improved')
 if m['delta_unsatisfied_Hbonds']>b['delta_unsatisfied_Hbonds']:reasons.append('more unsatisfied polar groups')
 if m['dG_REU']>min(0,b['dG_REU']-3):reasons.append('interface energy not improved/favorable')
 if m['shape_complementarity']<.45:reasons.append('shape complementarity')
 if m['minimum_glycosite_ND2_A']<8:reasons.append('glycosite proximity')
 row={**x,'final_polar_metrics':m,'parent_polar_metrics':b,'final_polar_gate_pass':not reasons,'final_polar_rejection_reasons':reasons};rows.append(row)
 (r/'final-polar-summary.json').write_text(json.dumps(rows,indent=2));print(x['id'],not reasons,m['matched_requested_sites'],m['dG_REU'],reasons,flush=True)
good=[x for x in rows if x['final_polar_gate_pass']];good.sort(key=lambda x:(x['final_polar_metrics']['delta_unsatisfied_Hbonds'],x['final_polar_metrics']['dG_REU']))
selected=[]
for x in good:
 if all(x['backbone_id']!=y['backbone_id'] for y in selected):selected.append(x)
 if len(selected)==3:break
(r/'selected-complex.json').write_text(json.dumps(selected,indent=2));(r/'final-polar-status.json').write_text(json.dumps({'stage':'complete','fold_passed':len(passed),'polar_passed':len(good),'selected':len(selected)}))
print('final complex candidates',len(selected))

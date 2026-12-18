
from pathlib import Path
import sys,json,traceback
from polar_utils import evaluate
r=Path(__file__).resolve().parent;shard=int(sys.argv[1])
cases={x['case_id']:x for x in json.loads((r/'cases.json').read_text())}
items=json.loads((r/'geometry-qualified.json').read_text())[shard::2];out=r/'native-polar-review';out.mkdir(exist_ok=True);rows=[];parents={}
try:
 for x in items:
  case=cases[x['case_id']];pid=case['id']
  if pid not in parents:parents[pid]=evaluate(case['base_pdb'],case['sequence'],case['requested_polar_sites'],out/(pid+f'_parent_s{shard}.pdb'))
  m=evaluate(x['input_pdb'],x['sequence_native'],case['requested_polar_sites'],out/(x['id']+'.pdb'));b=parents[pid]
  reasons=[]
  if m['matched_requested_sites']!=2:reasons.append('requested donor/acceptor pair incomplete')
  if m['strong_interface_hbond_count']<b['strong_interface_hbond_count']+1:reasons.append('no additional strong interface Hbond')
  if m['delta_unsatisfied_Hbonds']>b['delta_unsatisfied_Hbonds']:reasons.append('increased unsatisfied polar groups')
  if m['dG_REU']>min(0,b['dG_REU']-3):reasons.append('interface energy not improved/favorable')
  if m['shape_complementarity']<.45:reasons.append('poor shape complementarity')
  if m['minimum_glycosite_ND2_A']<8:reasons.append('glycosite proximity after repacking')
  if any(x['sequence_native'][i-1]=='C' for i in m['locked_polar_partner_positions']):reasons.append('Cys polar partner')
  row={**x,'polar_metrics':m,'parent_polar_metrics':b,'polar_gate_pass':not reasons,'polar_rejection_reasons':reasons,'locked_polar_partner_positions':m['locked_polar_partner_positions']}
  rows.append(row);(r/f'native-polar-results-{shard}.json').write_text(json.dumps(rows,indent=2));print(x['id'],m['matched_requested_sites'],m['strong_interface_hbond_count'],m['dG_REU'],reasons,flush=True)
 (r/f'native-polar-status-{shard}.json').write_text(json.dumps({'stage':'complete','count':len(rows)}))
except BaseException as e:
 (r/f'native-polar-status-{shard}.json').write_text(json.dumps({'stage':'failed','error':str(e),'traceback':traceback.format_exc()}));raise

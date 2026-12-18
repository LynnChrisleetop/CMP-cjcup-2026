
from pathlib import Path
import json
r=Path(__file__).resolve().parent
assert json.loads((r/'pipeline-status.json').read_text())['stage']=='no_interface_gate_pass'
rows=json.loads((r/'interface-screen.json').read_text())
assert not any(x.get('interface_gate_pass') for x in rows)
chosen=[]
for x in rows:
 if 'metrics' not in x:continue
 a=x['parent_metrics'];b=x['metrics']
 ok=(b['dG_REU']<=min(-.01,a['dG_REU']-5)
 and b['shape_complementarity']>=max(.5,a['shape_complementarity']+.05)
 and b['delta_unsatisfied_Hbonds']<=a['delta_unsatisfied_Hbonds']
 and b['total_interface_dSASA_A2']>=.9*a['total_interface_dSASA_A2']
 and x['backbone_CA_displacement_A']<=6
 and x['GRAVY']<=.5 and not x['Cys'] and not x['NXS_NXT']
 and x['minimum_glycosite_ND2_A']>=8 and x['minimum_uncertain_loop_CA_A']>=8)
 x['secondary_sidechain_gate_pass']=bool(ok)
 if ok:chosen.append({**x,'validation_role':'exploratory sidechain improvement; joint burial gate FAILED'})
chosen.sort(key=lambda x:x['metrics']['dG_REU']);chosen=chosen[:3]
(r/'interface-screen.json').write_text(json.dumps(rows,indent=2))
(r/'fold-screen-selection.json').write_text(json.dumps(chosen,indent=2))
(r/'fold-screen.fasta').write_text(''.join('>'+x['id']+'\n'+x['sequence']+'\n' for x in chosen))
(r/'secondary-design-rationale.json').write_text(json.dumps({'joint_gate_passed':0,'objective':'Test whether improved sidechain complementarity without increasing buried area can improve independent binding prediction. This is exploratory and does not satisfy the original joint burial objective.','criteria':{'dG_improvement_REU':5,'shape_complementarity_increase':.05,'minimum_SC':.5,'minimum_burial_fraction_of_parent':.9,'unsatisfied_groups':'no increase'},'selected':[x['id'] for x in chosen]},indent=2))
print('Exploratory sidechain variants',len(chosen),[x['id'] for x in chosen])

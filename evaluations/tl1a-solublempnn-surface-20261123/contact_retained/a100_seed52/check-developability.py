
from pathlib import Path
import sys,json
f=Path(sys.argv[1]);base=f.parent.parent
sys.argv[1]=str(f.parent/'contact_retained')
ctx={'__file__':str(f)}
exec(f.read_text().split('passed=[',1)[0].replace("decisions=json.loads((arm/'decisions.json').read_text())","decisions=[]"),ctx)
p=ctx['arm'];m=p/'a100_seed52';metrics=ctx['metrics']
sid='tl_solmpnn_a11e_a14r'
controls={'tl_i79t_contact_53A':'tl1a-i79t-recurrent-interface-20261123','tl_alt28_surface_79T':'tl1a-alternate-helix-surface-20261123'}
out={c:{i:metrics(base/d/f'contact_retained/ESM/seed{i}'/c/'model.pdb') for i in (46,47)} for c,d in controls.items()}
hold=m/'seed52/tl_i79t_contact_53A/model.pdb'
if hold.exists():out['tl_i79t_contact_53A'][52]=metrics(hold)
new= next(q for q in [m/'seed52'/sid/'model.pdb',p/'ESM/seed52'/sid/'model.pdb'] if q.is_file())
out[sid]={i:metrics(p/f'ESM/seed{i}'/sid/'model.pdb') for i in (46,47)}
out[sid][52]=metrics(new)
(m/'developability.json').write_text(json.dumps(out,indent=2))
for sid,items in out.items():print(sid,[(seed,round(d['hydrophobic_residue_SASA_fraction']*100,2),round(d['instability_proxy'],2)) for seed,d in items.items()])

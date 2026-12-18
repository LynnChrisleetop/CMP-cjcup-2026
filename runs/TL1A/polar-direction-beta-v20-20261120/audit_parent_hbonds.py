
from pathlib import Path
import json
import pyrosetta
from pyrosetta import rosetta as R
r=Path(__file__).resolve().parent
pyrosetta.init('-mute all')
sf=pyrosetta.get_fa_scorefxn();rows=[]
for x in json.loads((r.parent/'core-beta-remodel-v19-20261120/selected-complex.json').read_text()):
 p=pyrosetta.pose_from_pdb(str(r.parent/'core-beta-remodel-v19-20261120/interface-review'/(x['id']+'_repacked.pdb')));sf(p)
 h=R.core.scoring.hbonds.HBondSet();R.core.scoring.hbonds.fill_hbond_set(p,False,h)
 pairs=[]
 for i in range(1,h.nhbonds()+1):
  b=h.hbond(i);di=b.don_res();ai=b.acc_res()
  dc=p.pdb_info().chain(di);ac=p.pdb_info().chain(ai)
  if (dc=='D')==(ac=='D'):continue
  dh=p.residue(di).atom_base(b.don_hatm());da=p.residue(di).atom_name(dh).strip();aa=p.residue(ai).atom_name(b.acc_atm()).strip()
  pairs.append({'donor_chain':dc,'donor_residue':p.pdb_info().number(di),'donor_resname':p.residue(di).name3(),'donor_atom':da,'acceptor_chain':ac,'acceptor_residue':p.pdb_info().number(ai),'acceptor_resname':p.residue(ai).name3(),'acceptor_atom':aa,'energy_REU':float(b.energy())})
 rows.append({'id':x['id'],'cross_interface_hbonds':pairs})
(r/'parent-hbond-map.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))

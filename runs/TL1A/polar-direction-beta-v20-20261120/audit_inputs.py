
from pathlib import Path
import json,numpy as np
from rfd3.inference.input_parsing import DesignInputSpecification
r=Path(__file__).resolve().parent;cases={x['case_id']:x for x in json.loads((r/'cases.json').read_text())};specs=json.loads((r/'inputs/rfd3-inputs.json').read_text());audit=[]
for key,args in specs.items():
 aa=DesignInputSpecification.safe_init(**args).to_pipeline_input(example_id=key)['atom_array'];x=cases[key]
 core=(aa.chain_id=='D')&np.isin(aa.res_id,x['fixed_positions'])
 fixed=np.isin(aa.chain_id,['A','B','C'])|(core&np.isin(aa.atom_name,['N','CA','C','O']))
 mobile=(aa.chain_id=='D')&np.isin(aa.res_id,x['remodel_positions'])
 assert (aa.is_motif_atom_with_fixed_coord[fixed]==1).all() and (aa.is_motif_atom_with_fixed_seq[fixed|core]==1).all()
 assert (aa.is_motif_atom_with_fixed_coord[core&~fixed]==0).all()
 assert (aa.is_motif_atom_with_fixed_coord[mobile]==0).all() and (aa.is_motif_atom_with_fixed_seq[mobile]==0).all()
 sites=[]
 for site in x['requested_polar_sites']:
  mask=(aa.chain_id==site['chain'])&(aa.res_id==site['residue'])&(aa.atom_name==site['atom'])
  assert mask.sum()==1 and aa.res_name[mask][0]==site['resname'] and site['residue']==site['UniProt']-87
  assert getattr(aa,'active_'+site['role'])[mask][0]==1
  sites.append(site)
 assert int(aa.active_donor.sum())==1 and int(aa.active_acceptor.sum())==1
 audit.append({'case':key,'fixed_and_sequence_masks_verified':True,'polar_sites_verified':sites,'actual_donor_flags':int(aa.active_donor.sum()),'actual_acceptor_flags':int(aa.active_acceptor.sum())})
(r/'input-audit.json').write_text(json.dumps(audit,indent=2));print('verified',len(audit),'cases')

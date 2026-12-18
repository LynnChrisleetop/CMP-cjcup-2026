
from pathlib import Path
import json,numpy as np
from rfd3.inference.input_parsing import DesignInputSpecification
r=Path(__file__).resolve().parent;specs=json.loads((r/'inputs/rfd3-inputs-v2.json').read_text());audit=[]
parents={x['backbone_id']:x for x in json.loads((r/'parents-v2.json').read_text())}
for key,args in specs.items():
 spec=DesignInputSpecification.safe_init(**args)
 aa=spec.to_pipeline_input(example_id=key)['atom_array']
 parent=parents[key.rsplit('_p',1)[0]]
 target=np.isin(aa.chain_id,['A','B','C']);core=(aa.chain_id=='D')&np.isin(aa.res_id,parent['fixed_positions'])
 remodel=(aa.chain_id=='D')&np.isin(aa.res_id,parent['remodel_positions'])
 assert (aa.is_motif_atom_with_fixed_coord[target|core]==1).all()
 assert (aa.is_motif_atom_with_fixed_seq[target|core]==1).all()
 assert (aa.is_motif_atom_with_fixed_coord[remodel]==0).all()
 assert (aa.is_motif_atom_with_fixed_seq[remodel]==0).all()
 assert set(zip(aa.chain_id,aa.res_id))==set((c,i) for c,n in [('A',164),('B',164),('C',164),('D',80)] for i in range(1,n+1))
 audit.append({'spec':key,'atoms':len(aa),'fixed_target_and_core_atoms':int((target|core).sum()),'remodel_atoms':int(remodel.sum()),'masks_verified':True})
(r/'input-mask-audit-v2.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit))

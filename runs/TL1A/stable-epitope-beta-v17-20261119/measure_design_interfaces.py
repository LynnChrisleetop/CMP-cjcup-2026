from pathlib import Path
import json,copy
from Bio.PDB import PDBParser,ShrakeRupley
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True);sr=ShrakeRupley(n_points=200,probe_radius=1.4);items=[]
old=r.parent/'independent-beta-v16-20261119/selected-backbones.json'
for x in json.loads(old.read_text()):items.append({'id':x['id'],'group':'V16_native_design','path':x['input_pdb']})
p=r/'selected-backbones.json'
if p.exists():
 for x in json.loads(p.read_text()):items.append({'id':x['id'],'group':'V17_native_design','path':x['input_pdb']})
rows=[]
for x in items:
 st=parser.get_structure('c',x['path']);sr.compute(st,level='R')
 bound_b=sum(res.sasa for res in st[0]['D']);bound_t=sum(res.sasa for c in st[0] if c.id!='D' for res in c)
 free_b=copy.deepcopy(st);free_t=copy.deepcopy(st)
 for c in list(free_b[0]):
  if c.id!='D':free_b[0].detach_child(c.id)
 free_t[0].detach_child('D');sr.compute(free_b,level='R');sr.compute(free_t,level='R')
 solo_b=sum(res.sasa for res in free_b[0]['D']);solo_t=sum(res.sasa for c in free_t[0] for res in c)
 db=solo_b-bound_b;dt=solo_t-bound_t;assert db>=-.01 and dt>=-.01
 rows.append({**x,'binder_buried_SASA_A2':db,'target_buried_SASA_A2':dt,'total_delta_SASA_A2':db+dt,'half_delta_SASA_A2':(db+dt)/2,'binder_fraction_SASA_buried':db/solo_b,'method':'ShrakeRupley 200points probe1.4A; native RFD3 sidechains, not repacked selected MPNN sequence; geometry proxy, not affinity'})
(r/'design-interface-burial.json').write_text(json.dumps(rows,indent=2))
for x in rows:print(x['id'],round(x['binder_buried_SASA_A2'],1),round(x['binder_fraction_SASA_buried'],3))

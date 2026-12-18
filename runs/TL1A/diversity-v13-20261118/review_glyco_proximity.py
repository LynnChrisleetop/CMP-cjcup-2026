from pathlib import Path
import json,numpy as np,hashlib
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
data=json.loads((r/'independent-prediction-review.json').read_text());parser=PDBParser(QUIET=True);rows=[]
for e in data['records']:
 if e['id'] not in ['d20_v12_02','d20_v12_07','alt80_design_3_0','alt80_mpnn_3_0_t0_s1','alt80_contact_01'] and not e['id'].startswith('alt80_consensus'):continue
 m=parser.get_structure('s',str(Path(e['folder'])/'model.pdb'))[0];bc=e['binder']
 binder=[(i,a) for i,res in enumerate(m[bc],1) for a in res if a.element!='H'];xyz=np.array([a.coord for i,a in binder])
 hits=[]
 for c in m:
  if c.id==bc:continue
  rr=list(c)
  for full,uniprot in [(62,133),(158,229)]:
   res=rr[full-1];assert res.resname=='ASN'
   dist=np.linalg.norm(xyz-res['ND2'].coord,axis=1);ix=int(dist.argmin())
   hits.append({'target_chain':c.id,'full180_position':full,'UniProt_position':uniprot,'distance_ND2_to_binder_A':float(dist[ix]),'closest_binder_position':binder[ix][0],'closest_binder_atom':binder[ix][1].name})
 rows.append({'id':e['id'],'engine':e['engine'],'replicate':e['replicate'],'closest':min(hits,key=lambda x:x['distance_ND2_to_binder_A']),'all_sites':hits})
doc=Path('/pyg-vepfs/public/qlw/openfold3/docs/COMPLEX_API.md')
(r/'glycosylation-proximity-review.json').write_text(json.dumps({'scope':'N133/N229 are UniProt sequence-based annotations from prior archived source, not confirmed occupancy on competition reagent. These predictions contain proteins only and no glycans. ND2 distance is proximity screening, not a glycan clash calculation.','API_limitation':'Current local complex API documentation explicitly excludes protein-ligand covalent connections; no free NAG docking substituted for glycosylation.','local_API_document':str(doc),'local_API_document_sha256':hashlib.sha256(doc.read_bytes()).hexdigest(),'records':rows},indent=2))
for sid in ['d20_v12_02','alt80_design_3_0']:
 hit=[x['closest'] for x in rows if x['id']==sid]
 print(sid,sorted(hit,key=lambda x:x['distance_ND2_to_binder_A'])[:2])

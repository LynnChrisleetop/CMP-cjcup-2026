from pathlib import Path
import json,numpy as np,hashlib
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
st=PDBParser(QUIET=True).get_structure('t',r/'inputs/target_core_ABC.pdb')[0]
assert [len(c) for c in st]==[164,164,164]
assert st['A'][96].resname=='GLN' and st['A'][97].resname=='ALA'
heavy=np.array([a.coord for a in st.get_atoms() if a.element not in ['H','D']])
tangent=st['A'][99]['CA'].coord-st['A'][92]['CA'].coord;tangent/=np.linalg.norm(tangent)
specs={};audit=[]
for name,positions,shift in [('center',[96,97],0),('edge163',[92,96],-4),('edge170',[97,99],4)]:
 xyz=np.array([st['A'][i]['CB'].coord for i in positions]);center=xyz.mean(0)
 near=heavy[(np.linalg.norm(heavy[:,None,:]-xyz[None,:,:],axis=-1)<12).any(axis=1)]
 normal=center-near.mean(0);normal/=np.linalg.norm(normal)
 t=tangent-normal*np.dot(tangent,normal);t/=np.linalg.norm(t)
 normal_offset=10
 origin=center+normal*normal_offset+t*shift
 while np.linalg.norm(heavy-origin,axis=1).min()<7 and normal_offset<18:
  normal_offset+=2;origin=center+normal*normal_offset+t*shift
 assert np.linalg.norm(heavy-origin,axis=1).min()>=7
 specs['newpatch80_'+name]={'input':'target_core_ABC.pdb','contig':'80-80,/0,A17-180,/0,B17-180,/0,C17-180','select_hotspots':{'A'+str(i):'CB' for i in positions},'ori_token':origin.tolist()}
 audit.append({'id':name,'target_PDB_positions':positions,'UniProt_positions':[i+71 for i in positions],'origin':origin.tolist(),'tangential_offset_A':shift,'normal_offset_A':normal_offset,'minimum_origin_to_target_heavy_distance_A':float(np.linalg.norm(heavy-origin,axis=1).min())})
(r/'inputs/rfd3-inputs.json').write_text(json.dumps(specs,indent=2));(r/'inputs/geometry-conditions.json').write_text(json.dumps(audit,indent=2))
plan={'purpose':'Independent beta backbones and new TL1A epitope interface geometry, not additional time on V14 backbone','seeds':[1601,1602],'backbones_planned':12,'length':80,'geometry_conditions':audit,'fold_gate':{'AF2_monomer_models':[1,3],'minimum_pLDDT_each':80,'maximum_CA_RMSD_to_design_A_each':2.5,'single_query_MSA':True,'templates':False},'geometry_gate':{'minimum_beta_residues':24,'beta_exceeds_helix':True,'minimum_target_contact_residues_5A':5,'maximum_target_CA_RMSD_A':0.5,'minimum_interchain_backbone_distance_A':1.8,'new_patch_contact_required':True},'controls':['d20_v12_02','d20_v12_07','alt80_design_3_0'],'standard_target_MSA_sha256':'5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0','validation_policy':'Select up to 3 distinct passing backbones; fresh AF2 models1,3 and OF3 seeds42-45, with all original controls. If no folding passes, diagnose and adapt before complex validation.'}
(r/'plan.json').write_text(json.dumps(plan,indent=2));print(json.dumps(audit,indent=2))

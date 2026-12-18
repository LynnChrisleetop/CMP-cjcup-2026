
from pathlib import Path
import json,copy,numpy as np
from Bio.PDB import PDBParser,PDBIO,Select
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
r=Path(__file__).resolve().parent;v=r.parent/'core-beta-remodel-v19-20261120'
parents=json.loads((v/'selected-complex.json').read_text());specs={};cases=[];rejected=[]
full=(r.parent/'af2-independent-beta-v16-20261119/target.fasta').read_text().splitlines()[1]
class Heavy(Select):
 def accept_atom(self,a):return a.element not in ['H','D']
for x in parents:
 source=v/'interface-review'/(x['id']+'_repacked.pdb');st=PDBParser(QUIET=True).get_structure('p',source);m=st[0]
 assert ''.join(seq1(z.resname) for z in m['D'])==x['sequence']
 assert all(''.join(seq1(z.resname) for z in m[c])==full[16:] for c in 'ABC')
 kn=x['geometry_condition']=='stableKN';positions=[129,130] if kn else [221,222];indices=[i-87 for i in positions]
 names=['LYS','ASN'] if kn else ['GLN','GLU'];atoms=['NZ','OD1'] if kn else ['NE2','OE2']
 assert [m['A'][i].resname for i in indices]==names
 pivot=np.mean([m['A'][i][a].coord for i,a in zip(indices,atoms)],axis=0)
 ca=np.array([z['CA'].coord for z in m['D']]);normal=ca.mean(0)-pivot;normal/=np.linalg.norm(normal)
 targetbb=np.array([z[a].coord for c in 'ABC' for z in m[c] for a in ['N','CA','C','O']])
 gly=np.array([z['ND2'].coord for c in 'ABC' for j,z in enumerate(m[c],88) if j in [133,229] and 'ND2' in z])
 base=r/'inputs'/(x['backbone_id']+'_base.pdb');io=PDBIO();io.set_structure(st);io.save(str(base),Heavy())
 for direction in [-1,0,1]:
  chosen=None
  attempts=[(0,0),(0,.5),(0,1.),(0,2.),(0,2.5)] if direction==0 else [(direction*25,0),(direction*12,0),(direction*12,.5),(direction*12,1.0),(direction*12,2.0),(direction*12,2.5)]
  for angle,outward in attempts:
   q=copy.deepcopy(st);rot=Rotation.from_rotvec(normal*np.deg2rad(angle)).as_matrix()
   for a in q[0]['D'].get_atoms():a.coord=(a.coord-pivot)@rot.T+pivot+normal*outward
   bb=np.array([z[a].coord for z in q[0]['D'] for a in ['N','CA','C','O']]);bh=np.array([a.coord for a in q[0]['D'].get_atoms() if a.element not in ['H','D']])
   md=float(cdist(bb,targetbb).min());gd=float(cdist(bh,gly).min())
   if md>=1.8 and gd>=8:chosen=(q,angle,outward,md,gd);break
  if chosen is None:rejected.append({'parent':x['id'],'direction':direction,'reason':'no clash/glycosite-safe local orientation'});continue
  q,angle,outward,md,gd=chosen;key=('kn' if kn else 'qe')+{0:'_zero',1:'_pos',-1:'_neg'}[direction]
  file=r/'inputs'/(key+'.pdb');io.set_structure(q);io.save(str(file),Heavy())
  fixed={'A1-164':'ALL','B1-164':'ALL','C1-164':'ALL',**{f'D{i}':'BKBN' for i in x['fixed_positions']}}
  donor={f'A{indices[0]}':atoms[0]};acceptor={f'A{indices[1]}':atoms[1]}
  specs[key]={'input':str(file),'contig':'A1-164,/0,B1-164,/0,C1-164,/0,D1-80','partial_t':5.,'select_fixed_atoms':fixed,'select_unfixed_sequence':','.join(f'D{i}' for i in x['remodel_positions']),'select_hotspots':{**donor,**acceptor},'select_hbond_donor':donor,'select_hbond_acceptor':acceptor}
  cases.append({**x,'case_id':key,'base_pdb':str(base),'input_pdb':str(file),'yaw_degrees':angle,'outward_shift_A':outward,'minimum_input_backbone_distance_A':md,'minimum_input_glycosite_ND2_A':gd,'hotspot_chain':'A','hotspot_residues':indices,'hotspot_uniprot':positions,'requested_polar_sites':[{'chain':'A','residue':indices[0],'UniProt':positions[0],'resname':names[0],'atom':atoms[0],'role':'donor'},{'chain':'A','residue':indices[1],'UniProt':positions[1],'resname':names[1],'atom':atoms[1],'role':'acceptor'}]})
(r/'inputs/rfd3-inputs.json').write_text(json.dumps(specs,indent=2));(r/'cases.json').write_text(json.dumps(cases,indent=2));(r/'input-orientation-rejections.json').write_text(json.dumps(rejected,indent=2))
(r/'plan.json').write_text(json.dumps({'date':'2026-11-20','stage':'preflight','new_epitope_positions':[129,130,221,222],'standard_target_MSA_sha256':'5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0','protocol':'Core-preserved partial RFD3 with explicit target donor/acceptor conditioning and safe orientation alternatives; independently audit actual Rosetta hydrogen bonds and lock native partner residues in constrained SolMPNN; blind fold then complex validation','HBPLUS':'not installed; inference conditioning is supplied as input annotations; built-in HBPLUS metrics unavailable; independent Rosetta HBondSet verification required'},indent=2))
print('cases',[(x['case_id'],x['yaw_degrees'],x['outward_shift_A']) for x in cases]);print('rejected',rejected)

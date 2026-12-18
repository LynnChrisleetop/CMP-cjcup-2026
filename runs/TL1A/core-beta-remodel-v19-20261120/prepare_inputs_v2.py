
from pathlib import Path
import json,copy,numpy as np,pydssp
from Bio.PDB import PDBParser,PDBIO,Select,ShrakeRupley
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;old=r.parent/'interface-beta-v18-20261119'
parents=json.loads((old/'parents.json').read_text());specs={};audit=[]
class Heavy(Select):
 def accept_atom(self,a):return a.element not in ['H','D']
for x in parents:
 sid=x['backbone_id'];source=old/'docked'/sid/'parent-repacked.pdb'
 st=PDBParser(QUIET=True).get_structure('p',source);m=st[0];binder=list(m['D'])
 bb=np.array([[z[k].coord for k in ['N','CA','C','O']] for z in binder]);ss=''.join(pydssp.assign(bb,out_type='c3').tolist())
 mono=copy.deepcopy(st)
 for ch in list(mono[0]):
  if ch.id!='D':mono[0].detach_child(ch.id)
 ShrakeRupley(n_points=200).compute(mono,level='R');sasa=[float(z.sasa) for z in mono[0]['D']]
 target=np.array([z['CA'].coord for ch in m if ch.id!='D' for z in ch])
 near=cdist(bb[:,1],target).min(1)
 mutable={i+1 for i in range(80) if sasa[i]>=30 and near[i]<=12 and ss[i] in ['E','-']}
 # Add exposed immediate flanks so loop/edge remodeling has local continuity, without releasing buried beta core.
 for i in list(mutable):
  for j in [i-1,i+1]:
   if 1<=j<=80 and sasa[j-1]>=20 and near[j-1]<=13:mutable.add(j)
 # Fill short gaps and include flanks to release coherent loop/strand segments.
 ordered=sorted(mutable);groups=[]
 for pos in ordered:
  if not groups or pos-groups[-1][-1]>3:groups.append([pos])
  else:groups[-1].append(pos)
 mutable={j for g in groups for j in range(max(1,g[0]-1),min(80,g[-1]+1)+1)}
 fixed=[i for i in range(1,81) if i not in mutable]
 assert len(fixed)>=30 and sum(ss[i-1]=='E' for i in fixed)>=15,(sid,len(fixed),ss,mutable)
 clean=r/'inputs'/(sid+'.pdb');io=PDBIO();io.set_structure(st);io.save(str(clean),Heavy())
 uniprot=[129,130] if x['geometry_condition']=='stableKN' else [221,222]
 anchors=[i-87 for i in uniprot]
 expected=['LYS','ASN'] if x['geometry_condition']=='stableKN' else ['GLN','GLU']
 assert [m['A'][i].resname for i in anchors]==expected
 bxyz=np.array([a.coord for z in binder for a in z if a.element not in ['H','D']])
 chain=min(['A','B','C'],key=lambda c:sum(float(np.linalg.norm(bxyz-m[c][i]['CA'].coord,axis=1).min()) for i in anchors))
 fixedsel={'A1-164':'ALL','B1-164':'ALL','C1-164':'ALL',**{f'D{i}':'ALL' for i in fixed}}
 for noise in [5,10]:
  key=f'{sid}_p{noise}'
  specs[key]={'input':str(clean),'contig':'A1-164,/0,B1-164,/0,C1-164,/0,D1-80','partial_t':float(noise),'select_fixed_atoms':fixedsel,'select_unfixed_sequence':','.join(f'D{i}' for i in sorted(mutable)),'select_hotspots':{f'{chain}{i}':'ALL' for i in anchors}}
 audit.append({**x,'input_pdb':str(clean),'secondary_structure':ss,'residue_SASA_A2':sasa,'target_min_CA_distance_A':near.tolist(),'remodel_positions':sorted(mutable),'fixed_positions':fixed,'fixed_beta_residues':sum(ss[i-1]=='E' for i in fixed),'hotspot_uniprot':uniprot,'hotspot_chain':chain,'hotspot_residues':anchors})
(r/'inputs/rfd3-inputs-v2.json').write_text(json.dumps(specs,indent=2));(r/'parents-v2.json').write_text(json.dumps(audit,indent=2))
(r/'plan.json').write_text(json.dumps({'stage':'preflight','date':'2026-11-20','new_epitope_positions':[129,130,221,222],'standard_target_MSA_sha256':'5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0','protocol':'Partial RFD3 noise 5/10 A; target and non-interface beta core fixed in coordinates and sequence; remodel exposed interface loops/strand segments, unchanged length80; 2 seeds; constrained SolMPNN then blind fold/complex validation','parents':str(r/'parents-v2.json')},indent=2))
for a in audit:print(a['backbone_id'],'remodel',a['remodel_positions'],'fixed',len(a['fixed_positions']),'fixed beta',a['fixed_beta_residues'])

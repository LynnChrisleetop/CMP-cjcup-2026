from pathlib import Path
import json
import numpy as np
from Bio.PDB import PDBParser,ShrakeRupley
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A';parser=PDBParser(QUIET=True)
index=json.loads((runs/'interface-consensus-v12-20261118/ipsae/source-index.json').read_text())
epitope_counts={};permodel=[]
for x in index:
 if x['id']!='d20_v12_02':continue
 m=parser.get_structure('s',Path(x['folder'])/'model.pdb')[0];chains=list(m);b=np.array([a.coord for a in chains[-1].get_atoms() if a.element!='H'])
 positions=set()
 for ch in chains[:3]:
  for j,res in enumerate(ch,1):
   atoms=np.array([a.coord for a in res if a.element!='H'])
   if np.linalg.norm(atoms[:,None]-b[None,:],axis=-1).min()<5:positions.add(j)
 for pos in positions:epitope_counts[pos]=epitope_counts.get(pos,0)+1
 permodel.append({'engine':x['engine'],'replicate':x['replicate'],'full180_contact_positions':sorted(positions)})
old=set(epitope_counts);old_core={i-16 for i in old if i>16}
m=parser.get_structure('t',runs/'boltzgen-v7-helical80-20261118/target_ABC.pdb')[0]
sr=ShrakeRupley(n_points=200,probe_radius=1.4);sr.compute(m,level='R')
oldxyz=np.array([res['CA'].coord for ch in m for j,res in enumerate(ch,1) if j in old_core])
glyco=np.array([list(ch)[pos-1]['ND2'].coord for ch in m for pos in [46,142]])
nterm=np.array([list(ch)[0]['CA'].coord for ch in m])
rows=[]
for j,res in enumerate(m['A'],1):
 xyz=res['CA'].coord
 rows.append({'core_position':j,'full_position':j+16,'uniprot_position':j+87,'aa':seq1(res.resname),'SASA_A2':float(res.sasa),'old_epitope_min_CA_A':float(np.linalg.norm(oldxyz-xyz,axis=1).min()),'glyco_site_min_distance_A':float(np.linalg.norm(glyco-xyz,axis=1).min()),'N_terminus_min_CA_A':float(np.linalg.norm(nterm-xyz,axis=1).min()),'xyz':xyz.tolist()})
allowed=[x for x in rows if x['SASA_A2']>=30 and x['core_position'] not in old_core and x['old_epitope_min_CA_A']>=12 and x['glyco_site_min_distance_A']>=10 and x['N_terminus_min_CA_A']>=10]
patches=[]
for center in allowed:
 members=[x for x in allowed if np.linalg.norm(np.array(x['xyz'])-center['xyz'])<=10]
 hydrophobic=[x for x in members if x['aa'] in 'AVILMFYW']
 if len(members)>=3 and hydrophobic:
  patches.append({'center':center['core_position'],'members':[x['core_position'] for x in members],'SASA_sum_A2':sum(x['SASA_A2'] for x in members),'hydrophobic':[x['core_position'] for x in hydrophobic]})
patches.sort(key=lambda x:x['SASA_sum_A2'],reverse=True)
result={'old_epitope_full180_union':sorted(old),'old_epitope_core164_union':sorted(old_core),'per_model_old_epitope':permodel,'surface_residues':rows,'eligible_alternative_surface':allowed,'patches':patches,'method':'Conservative union of v12_02 AF2/OF3 5A heavy-atom contacts mapped by identical target positions; distance exclusion against all three symmetry-equivalent copies. Trimer SASA and glycosylation/N-terminal proximity are geometric heuristics, not experimental accessibility.'}
(r/'epitope-map.json').write_text(json.dumps(result,indent=2))
print('old contacts',sorted(old_core));print('eligible',[(x['core_position'],x['aa'],round(x['SASA_A2']),round(x['old_epitope_min_CA_A'],1)) for x in allowed]);print('patches',patches[:6])

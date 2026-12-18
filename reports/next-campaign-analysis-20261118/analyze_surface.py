from pathlib import Path
import json,numpy as np
from Bio.PDB import PDBParser,ShrakeRupley
p=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026')
r=p/'reports/next-campaign-analysis-20261118'
target=p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb'
m=PDBParser(QUIET=True).get_structure('t',target)[0]
ShrakeRupley(n_points=240).compute(m,level='R')
rows=[]
for res in m['A']:
 if 'CA' not in res:continue
 side=[a for a in res if a.name not in ['N','CA','C','O','OXT'] and a.element!='H']
 rows.append({'id':res.id[1],'aa':res.resname,'sasa':float(res.sasa),'side_sasa':sum(float(a.sasa) for a in side),'ca':[float(x) for x in res['CA'].coord]})
hyd={'PHE','TYR','TRP','ILE','LEU','MET','VAL'}
patches=[]
for x in rows:
 if x['aa'] not in hyd or x['side_sasa']<25:continue
 neighbors=[y for y in rows if y['aa'] in hyd and y['side_sasa']>=20 and np.linalg.norm(np.array(x['ca'])-y['ca'])<=10]
 patches.append({'anchor':x['id'],'members':[y['id'] for y in neighbors],'side_sasa_sum':sum(y['side_sasa'] for y in neighbors)})
patches.sort(key=lambda x:x['side_sasa_sum'],reverse=True)
(r/'target-surface.json').write_text(json.dumps({'residues':rows,'hydrophobic_patch_candidates':patches},indent=2))
print('OLD', [x for x in rows if 35<=x['id']<=39])
print('PATCHES',patches[:12])
for name in ['a100-stagegreedy-v3-20261118','a100-stagebest-v4-20261118']:
 s=p/'runs/TL1A'/name/'artifacts/stage-snapshots/TL1A_l72_s987751'
 f=s/'greedy_final.pdb'
 if not f.exists():print('missing',f);continue
 mod=PDBParser(QUIET=True).get_structure('d',f)[0]
 ta=list(mod['A']);br=list(mod['B'])
 contacts=[]
 for i,res in enumerate(ta):
  atoms=np.array([a.coord for a in res if a.element!='H'])
  bb=np.array([a.coord for rr in br for a in rr if a.element!='H'])
  dist=float(np.linalg.norm(atoms[:,None,:]-bb[None,:,:],axis=-1).min())
  if dist<4:contacts.append({'original_chain':'ABC'[i//164],'author_res':17+i%164,'aa':res.resname,'distance':dist})
 j=json.loads((s/'greedy_final.json').read_text())
 out={'name':name,'metrics':j['log'],'contacts_under4A':contacts}
 (r/(name+'-interface.json')).write_text(json.dumps(out,indent=2))
 print('CONTACTS',name,contacts)

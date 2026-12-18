from pathlib import Path
import json,numpy as np,pydssp
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent;root=r/'fold-screen';rows=[]
for shard in [0,1]:
 assert json.loads((root/f'status-{shard}.json').read_text())['stage']=='complete'
 rows.extend(json.loads((root/f'results-{shard}.json').read_text()))
parser=PDBParser(QUIET=True)
for row in rows:
 st=parser.get_structure('m',root/row['id']/(row['model']+'.pdb'))[0]
 residues=[res for ch in st for res in ch]
 coords=np.array([[res[k].coord for k in ['N','CA','C','O']] for res in residues])
 ss=''.join(pydssp.assign(coords,out_type='c3').tolist())
 row.update(secondary_structure=ss,beta_residues=ss.count('E'),helix_residues=ss.count('H'))
selected=json.loads((r/'fold-screen-selection.json').read_text());summaries=[]
for x in selected:
 rr=[y for y in rows if y['id']==x['id']];assert len(rr)==2
 summaries.append({**x,'fold_gate_pass':all(y['pLDDT']>=80 and y['CA_RMSD_to_design_A']<=2.5 and y['beta_residues']>=20 and y['beta_residues']>y['helix_residues'] for y in rr),'minimum_monomer_pLDDT':min(y['pLDDT'] for y in rr),'maximum_monomer_RMSD_A':max(y['CA_RMSD_to_design_A'] for y in rr)})
passed=[x for x in summaries if x['fold_gate_pass']];best=[]
for bid in sorted({x['backbone_id'] for x in passed}):
 pool=[x for x in passed if x['backbone_id']==bid];top=max(x['minimum_monomer_pLDDT'] for x in pool)
 preferred=[x for x in pool if x['context'] in ['complex','RFD3_native'] and x['minimum_monomer_pLDDT']>=top-5]
 best.append(max(preferred or pool,key=lambda x:x['minimum_monomer_pLDDT']))
best.sort(key=lambda x:x['minimum_monomer_pLDDT'],reverse=True)
conditions={x['id']:x['condition'] for x in json.loads((r/'selected-backbones.json').read_text())}
for x in best:x['geometry_condition']=conditions[x['backbone_id']]
representatives=[]
for condition in ['stableQE','stableDI','stableKN']:
 pool=[x for x in best if x['geometry_condition']==condition]
 if pool:representatives.append(pool[0])
for x in best:
 if len(representatives)>=3:break
 if x not in representatives:representatives.append(x)
best=representatives[:3]
(root/'results.json').write_text(json.dumps(rows,indent=2));(r/'fold-screen-summary.json').write_text(json.dumps(summaries,indent=2));(r/'selected-complex.json').write_text(json.dumps(best,indent=2))
print('screened',len(selected),'passed',len(passed),'selected distinct backbones',len(best),flush=True)
for x in best:print(x['id'],x['context'],x['minimum_monomer_pLDDT'],x['maximum_monomer_RMSD_A'],flush=True)

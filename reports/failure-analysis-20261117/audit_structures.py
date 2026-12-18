from pathlib import Path
import json,collections,numpy as np
from Bio.PDB import PDBParser,Superimposer
from scipy.spatial import cKDTree
p=Path(__file__).resolve().parents[2]
r=Path(__file__).resolve().parent
source=p/'targets/TL1A/prepared/2026-11-03/human/design_input/2RE9_assembly_ABC.pdb'
files=[source]+sorted((p/'runs/TL1A/a100-pilot-20261117T132915/artifacts/design/Trajectory/Clashing').glob('*.pdb'))
report=[]
src=PDBParser(QUIET=True).get_structure('src',source)[0];source_ca=[res['CA'] for ch in src for res in ch if 'CA' in res]
for f in files:
 m=PDBParser(QUIET=True).get_structure('x',f)[0]
 cas=[a for a in m.get_atoms() if a.name=='CA'];coords=np.array([a.coord for a in cas]);pairs=cKDTree(coords).query_pairs(2.5)
 counts=collections.Counter();details=[]
 def info(a):
  c=a.get_parent().get_parent().id;n=a.get_parent().id[1];return {'chain':c,'residue':n,'resname':a.get_parent().resname,'plddt':a.bfactor}
 for i,j in sorted(pairs):
  a,b=cas[i],cas[j];ai,bi=info(a),info(b)
  if ai['chain']==bi['chain'] and abs(ai['residue']-bi['residue'])<=1:continue
  typ='target_internal' if ai['chain']==bi['chain']=='A' else ('binder_internal' if ai['chain']==bi['chain']=='B' else 'between_chains')
  counts[typ]+=1;details.append({'a':ai,'b':bi,'distance':float(np.linalg.norm(a.coord-b.coord)),'type':typ})
 item={'file':str(f),'chains':{c.id:len([q for q in c if 'CA' in q]) for c in m},'ca_clashes':dict(counts),'pairs':details}
 if f!=source:
  target=[q['CA'] for q in m['A'] if 'CA' in q]
  if len(target)==len(source_ca):
   sup=Superimposer();sup.set_atoms(source_ca,target);item['target_global_ca_rmsd']=sup.rms
   item['target_block_rmsd']=[]
   for k in range(3):
    sup=Superimposer();sup.set_atoms(source_ca[k*164:(k+1)*164],target[k*164:(k+1)*164]);item['target_block_rmsd'].append(sup.rms)
  item['binder_mean_ca_bfactor']=float(np.mean([q['CA'].bfactor for q in m['B'] if 'CA' in q]))
 report.append(item)
(r/'structural-audit.json').write_text(json.dumps(report,indent=2))
for x in report:print(json.dumps({k:v for k,v in x.items() if k!='pairs'}))
for x in report[1:]:print('EXAMPLE_CLASHES',Path(x['file']).name,json.dumps(x['pairs'][:8]))

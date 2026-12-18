from pathlib import Path
import json
from boltzgen.data.mol import load_canonicals
from boltzgen.data.parse.schema import YamlDesignParser
r=Path(__file__).resolve().parent
cache=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/cache/boltzgen-v6/models')
moldir=next(cache.glob('datasets--boltzgen--inference-data/snapshots/*/mols.zip'))
mols=load_canonicals(moldir=moldir)
p=YamlDesignParser(moldir).parse_yaml(r/'design.yaml',mols,moldir)
s=p.structure
out=[]
for chain in s.chains:
 if chain['name'] not in ['A','B','C']:continue
 for ri in range(chain['res_idx'],chain['res_idx']+chain['res_num']):
  res=s.residues[ri]
  for ai in range(res['atom_idx'],res['atom_idx']+res['atom_num']):
   atom=s.atoms[ai]
   if not atom['is_present']:out.append({'chain':str(chain['name']),'observed_index':int(ri-chain['res_idx']+1),'residue':str(res['name']),'atom':str(atom['name'])})
(r/'missing-target-atoms.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out))

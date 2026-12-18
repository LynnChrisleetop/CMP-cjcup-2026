import json,shutil,subprocess,os
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
import numpy as np
e=Path.cwd()
w=e/'il7ra-independent-pilot-20261125';w.mkdir(exist_ok=True)
prior=e/'competition-expansion-followup-20261122/IL7RA'
lead=e/'il7ra-holdout-20261125'
p=PDBParser(QUIET=True)
source=prior/'target.pdb';target=p.get_structure('t',source)[0]['B']
seeds=[p.get_structure('m',lead/f'seed{s}/il7_long_design_7_1/model.pdb')[0] for s in [54,55]]
alphabet=lambda chain:''.join(seq1(z.resname) for z in chain)
align=PairwiseAligner(match_score=2,mismatch_score=-4,open_gap_score=-8,extend_gap_score=-1)
a=align.align(alphabet(seeds[0]['A']),alphabet(target))[0]
mapping={i+1:j+1 for (l,h),(l2,h2) in zip(*a.aligned) for i,j in zip(range(l,h),range(l2,h2))}
spec=json.loads((prior/'design.yaml').read_text())
cl=spec['entities'][1]['file']['binding_types'][0]['chain']
exclude=set(map(int,cl['not_binding'].split(',')))
dists=np.stack([cdist([r['CA'].coord for r in m['A']],[r['CA'].coord for r in m['D']]).min(axis=1) for m in seeds])
hot=[(float(z),i+1,mapping[i+1]) for i,z in enumerate(dists.max(axis=0)) if i+1 in mapping and mapping[i+1] not in exclude and z<8 and abs(i+1-162)>3]
top=sorted(hot)[:4];assert len(top)==4
cl['binding']=','.join(str(x[2]) for x in top)
spec['entities'][0]['protein']['sequence']='76..88'
spec['entities'][1]['file']['path']=str(source.resolve())
(w/'design.yaml').write_text(json.dumps(spec,indent=2))
(w/'target-anchor-audit.json').write_text(json.dumps({'max_distance_in_both_seeds_A_logical_full_index_observed_index':top,'full_MSA_source':'il7ra-holdout-20261125','intent':'new binder backbones of shorter length at the cross-seed 7_1 target surface, no parental binder coordinates'},indent=2))
shutil.copytree(lead/'inputs',w/'inputs',dirs_exist_ok=True)
shutil.copy2(lead/'predict.py',w/'predict.py')
fold=(e/'tl1a-rfd4-comparison-20261125/rfd3_arm/ESM/fold-only.py').read_text().replace("root.parent/'selected.json'","root/'selected.json'").replace("coords(row['source'],'D')","coords(row['source'],row['binder_chain'])")
(w/'fold-only.py').write_text(fold)
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
runtime='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12'
env=dict(os.environ,PYTHONPATH=str(base/'opt/boltzgen-v6-env/lib/python3.12/site-packages'),HF_HUB_OFFLINE='1')
cmd=[runtime,str(base/'opt/boltzgen-v6-env/bin/boltzgen'),'check',str(w/'design.yaml'),'--output',str(w/'checked'),'--cache',str(base/'cache/boltzgen-v6/models')]
with (w/'input-check.log').open('w') as log:subprocess.run(cmd,cwd=w,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=80,env=env)
print(top)

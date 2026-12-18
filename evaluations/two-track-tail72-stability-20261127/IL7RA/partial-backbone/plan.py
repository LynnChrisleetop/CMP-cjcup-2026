from pathlib import Path
from collections import Counter
import json
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
from rfd3.inference.input_parsing import DesignInputSpecification

root=Path(__file__).resolve().parent
arch=json.load(open(root.parent/'archive-audit.json'))
item=next(x for x in arch if x['id']=='il7_boltz_independent_design_1_0')
assert item['previous_fold']['passed'] and item['dual_glycan_pass']
assert item['probe_frames']['raw']['both_groups'] and not item['raw_hard_overlaps']
ref=Path(item['source'])
p=PDBParser(QUIET=True)
m=p.get_structure('ref',ref)[0]
b=list(m['D'])
n=len(b)
target=np.array([a.coord for a in m['A'].get_atoms() if a.element not in ('H','D')])
backbone=np.array([a['CA'].coord for a in b])
d=cdist(backbone,backbone)
contacts=(d<8)&(abs(np.arange(n)[:,None]-np.arange(n))>=5)
nearest=cdist(backbone,target).min(1)
windows=[]
for j in range(n-4):
    ids=range(j,j+5)
    if nearest[list(ids)].min()<9:continue
    count=sum(int(contacts[i].sum()) for i in ids)
    windows.append((count,j))
assert windows
windows.sort(reverse=True)
first=windows[0][1]
second=next(j for c,j in windows if c>=6 and abs(j-first)>15)
segments=[f'D{j+1}-{j+5}' for j in sorted([first,second])]
hotspots={f'A{i-20}':('CB' if 'CB' in m['A'][i-20] else 'CA') for i in sum(item['groups'],[])}
specs={}
proof={}
for noise in (2,5):
    tag=f'archive1_partial{noise}'
    bcode='D1-'+str(n)
    must_fix={'A1-219':'ALL',**{segment:'BKBN' for segment in segments}}
    cfg=dict(input=str(ref),contig=f'{bcode},/0,A1-219',partial_t=noise,select_fixed_atoms=must_fix,
             select_unfixed_sequence=bcode,select_hotspots=hotspots,infer_ori_strategy='hotspots')
    arr,_=DesignInputSpecification(**cfg).build(return_metadata=True)
    isa=arr.atom_name=='CA'
    ca_by_chain=Counter(arr.chain_id[isa])
    fixed=Counter(arr.chain_id[isa & arr.is_motif_atom_with_fixed_coord])
    assert sorted(ca_by_chain.values())==[n,219] and sorted(fixed.values())==[10,219],(ca_by_chain,fixed)
    specs[tag]=cfg
    proof[tag]=dict(ca_by_chain=ca_by_chain,fixed_CA_by_output_chain=fixed)
(root/'design.json').write_text(json.dumps(specs,indent=2)+chr(10))
(root/'input-preflight.json').write_text(json.dumps(dict(candidate=item['id'],native_design=item['source'],length=n,
 fold=item['previous_fold'],fixed_core_segments=segments,proof=proof,
 alternate_partial_displacement_A=[2,5],full_seed_sets=[129,130,131],note='CPU input proof only; no generator or GPU queued'),indent=2)+chr(10))
print(segments,proof)

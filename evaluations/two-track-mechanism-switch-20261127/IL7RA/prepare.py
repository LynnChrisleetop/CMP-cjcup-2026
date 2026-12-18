from pathlib import Path
import csv,hashlib,json
from itertools import product
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from collections import Counter
from rfd3.inference.input_parsing import DesignInputSpecification
import numpy as np
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
ev=r.parents[1]
cal=ev/'two-track-calibration-20261125'
project=ev.parent
def digest(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def save(f,x):(r/f).write_text(json.dumps(x,indent=2)+'\n')
p=PDBParser(QUIET=True)
target=r/'target-A.pdb'
chain=p.get_structure('target',target)[0]['A']
assert [x.id[1] for x in chain]==list(range(1,220))
assert ''.join(seq1(x.resname) for x in chain)==(cal/'bridge/IL7RA/inputs/target.fasta').read_text().splitlines()[1]
groups=[[75,77,79],[158,159,161]]
hotspots={f'A{n-20}':('CB' if 'CB' in chain[n-20] else 'CA') for n in sum(groups,[])}
reference=[]
for seed in (61,62,63):
    for id in ('il7_long_design_7_1','il7_boltz_independent_design_3_0'):
        file=cal/f'IL7RA-surface/inference/seed{seed}/{id}/model.pdb'
        model=p.get_structure('control',file)[0]
        coords=np.array([a.coord for a in model['D'].get_atoms() if a.element not in ('H','D')])
        d={j:float(cdist([a.coord for a in model['A'][j-20] if a.element not in ('H','D')],coords).min())
           for j in sum(groups,[])}
        assert all(sum(d[j]<4.5 for j in g)>=2 for g in groups)
        reference.append(dict(candidate_id=id,seed=seed,contact_min_A=d,
             ordered_zone_distance_A=float(np.linalg.norm(np.mean([model['A'][i-20]['CA'].coord for i in groups[0]],0)-
                                                     np.mean([model['A'][i-20]['CA'].coord for i in groups[1]],0))),
             source=str(file),sha256=digest(file)))
config={f'cross_{n}':dict(input=str(target),contig=f'{n}-{n},/0,A1-219',select_fixed_atoms=True,
                           select_hotspots=hotspots,infer_ori_strategy='hotspots') for n in (76,84)}
verify={}
for tag,x in config.items():
    spec=DesignInputSpecification(**x)
    arr,_=spec.build(return_metadata=True)
    isa=arr.atom_name=='CA'
    total=Counter(arr.chain_id[isa])
    fixed=Counter(arr.chain_id[isa & arr.is_motif_atom_with_fixed_coord])
    assert sorted(total.values())==[int(tag.rsplit('_',1)[-1]),219] and list(fixed.values())==[219],(total,fixed)
    verify[tag]=dict(CA_by_output_chain=total,fixed_CA_by_output_chain=fixed)
seeds=[106,107,108]
with (project/'registry/evaluations.tsv').open() as fh:
    records=csv.DictReader(fh,delimiter='\t')
    assert not [q for q in records if q['target_id']=='IL7RA' and q['seed'] in list(map(str,seeds))]
plans=dict(preregister=dict(seeds=seeds,protocol='paper_schedule',absolute_ipSAE_min=.55,
      comparison_with_7_1='same seed evidence separately recorded',
      pose_RMSD_max_A=3,pose_Jaccard_min=.60,max_screen_nominees=2,target_sha256=digest(target)),
      cross_domain=dict(zones_uniprot=groups,alignment_core_uniprot=list(range(30,101))+list(range(130,206)),
                        scaffold_lengths=[76,84],generation_seed=9405,total_prototypes=4,mpnn_sequences=2))
save('design.json',config)
save('generation-inputs.json',plans)
save('input-preflight.json',dict(output_shapes=verify,verified_contact_regions=reference,target_sha256=digest(target)))

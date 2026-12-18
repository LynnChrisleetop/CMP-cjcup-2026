from pathlib import Path
import csv,hashlib,json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from rfd3.inference.input_parsing import DesignInputSpecification
from collections import Counter
r=Path(__file__).resolve().parent
p=r.parent
project=r.parents[3]
def read(path):return json.loads(path.read_text())
def save(file,x):(r/file).write_text(json.dumps(x,indent=2)+'\n')
def digest(file):return hashlib.sha256(file.read_bytes()).hexdigest()
input=p/'coordinates/cross_76_1.pdb'
m=PDBParser(QUIET=True).get_structure('ref',input)[0]
assert [len(m['A']),len(m['D'])]==[219,76]
head,tail=m['D'][1],m['D'][76]
junction=float(np.linalg.norm(tail['C'].coord-head['N'].coord))
assert junction<4
t=[a.coord for a in m['A'].get_atoms() if a.element not in ('D','H')]
new_termini=[m['D'][40],m['D'][41]]
min_new_ends=float(min(cdist([a.coord for a in x if a.element not in ('D','H')],t).min() for x in new_termini))
assert min_new_ends>15
ShrakeRupley(n_points=200).compute(m['D'],level='R')
sasa=[float(x.sasa) for x in new_termini]
assert min(sasa)>100
p0=read(p/'generation-inputs.json')
hotspots=read(p/'design.json')['cross_76']['select_hotspots']
conditions={}
verification={}
for loop in (2,3):
    length=76+loop
    label=f'cycle_{length}'
    values=dict(input=str(input),contig=f'D41-76,{loop}-{loop},D1-40,/0,A1-219',
                select_fixed_atoms=True,select_hotspots=hotspots,infer_ori_strategy='hotspots')
    spec=DesignInputSpecification(**values)
    arr,_=spec.build(return_metadata=True)
    is_ca=arr.atom_name=='CA'
    totals=Counter(arr.chain_id[is_ca])
    fixed=Counter(arr.chain_id[is_ca & arr.is_motif_atom_with_fixed_coord])
    assert sorted(totals.values())==[length,219] and sorted(fixed.values())==[76,219],(totals,fixed)
    bx=next(k for k,v in totals.items() if v==length)
    raw=arr[is_ca & (arr.chain_id==bx)]
    mask=np.asarray(raw.is_motif_atom_with_fixed_coord,dtype=bool)
    assert np.array_equal(np.flatnonzero(~mask),np.arange(36,36+loop))
    old=np.array([m['D'][i]['CA'].coord for i in [*range(41,77),*range(1,41)]])
    # Compare invariant distances, which permits the generator's own coordinate origin.
    error=float(np.max(np.abs(cdist(old,old)-cdist(raw.coord[mask],raw.coord[mask]))))
    assert error<.01,error
    conditions[label]=values
    verification[label]=dict(total_CA_by_chain=dict(totals),fixed_CA_by_chain=dict(fixed),bridge_length=loop,
         unfixed_new_sequence_indices=[i+1 for i in range(36,36+loop)],max_fixed_CA_pair_distance_error_A=error)
p0['preregister']['seeds']=[109,110,111]
p0['preregister']['generation_reference_sha256']=digest(input)
p0['cross_domain']['scaffold_lengths']=[78,79]
p0['cross_domain']['generation_seed']=9410
p0['cross_domain']['total_prototypes']=2
with (project/'registry/evaluations.tsv').open() as fh:
 assert not [a for a in csv.DictReader(fh,delimiter='\t') if a['target_id']=='IL7RA' and int(a['seed'] if a['seed'].isdigit() else 0) in (109,110,111)]
save('design.json',conditions)
save('generation-inputs.json',p0)
save('input-preflight.json',dict(verification=verification,baseline_native_hash=digest(input),
    old_end_C76_N1_A=junction,new_termini_min_heavy_to_target_A=min_new_ends,new_termini_sasa_A2=sasa))

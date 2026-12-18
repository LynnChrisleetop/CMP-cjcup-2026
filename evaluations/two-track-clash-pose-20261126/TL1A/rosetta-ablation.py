from pathlib import Path
import json

import numpy as np
import pyrosetta as prs
from Bio.PDB.SASA import ShrakeRupley
from pyrosetta import rosetta as ro
from scipy.spatial.distance import cdist

from geometry import clashes, coord, hc, key, read

work = Path(__file__).resolve().parent
input_audit = json.loads((work/'geometry-audit.json').read_text())
source_folder = Path(input_audit['coordinates']['original_75'])
neighbor = input_audit['raw']['original_75']['physical_neighbor']
output = work/'rotamer-diagnostics'
output.mkdir(exist_ok=True)

def inspect(model):
    model=model.copy()
    for atom in list(model.get_atoms()):
        if atom.element in ('H','D'):
            atom.parent.detach_child(atom.id)
    binder = hc(model['D'])
    target = [atom for chain in model if chain.id != 'D' for atom in hc(chain)]
    distances = cdist(coord(binder), coord(target))
    contacts = {(binder[i].parent.id[1],target[j].parent.id[1])
                for i,j in zip(*(distances<4.5).nonzero()) if target[j].parent.parent.id == neighbor}
    hard = clashes(binder,target,distances)
    arg, tyr = model['D'][30], model[neighbor][117]
    polar = (arg['NE'],arg['NH1'],arg['NH2'],tyr['OH'])
    sasa = ShrakeRupley(n_points=100)
    sasa.compute(model)
    complex_sasa = {key(a):float(a.sasa) for a in polar}
    for chain in (model['D'],model[neighbor]):
        sasa.compute(chain)
    burial = [dict(atom=key(a), complex_A2=complex_sasa[key(a)], isolated_chain_A2=float(a.sasa),
                   delta_buried_A2=float(a.sasa)-complex_sasa[key(a)]) for a in polar]
    return dict(min_crosschain_heavy_A=float(distances.min()),hard_overlap_total=len(hard),
                atom_pair_A=float(np.linalg.norm(arg['NH1'].coord-tyr['OH'].coord)),
                local_polar_SASA=burial), contacts, hard

prs.init('-constant_seed -jran 1259 -mute all -no_fconfig')
score = prs.create_score_function('ref2015')
pose = prs.pose_from_pdb(str(source_folder/'model.pdb'))
selectors = {'arg30_only':[('D',30)],'tyr117_only':[(neighbor,117)],
             'both':[('D',30),(neighbor,117)]}
initial = read(source_folder)
raw, raw_contacts, raw_hard = inspect(initial)
all_rows = {'original':dict(**raw,neighbor_contacts_retained=len(raw_contacts),neighbor_contacts_denominator=len(raw_contacts))}
for tag,selected in selectors.items():
    candidate = pose.clone()
    positions = {pose.pdb_info().pdb2pose(chain,index) for chain,index in selected}
    assert all(positions)
    task = ro.core.pack.task.TaskFactory.create_packer_task(candidate)
    task.restrict_to_repacking()
    for i in range(1,pose.size()+1):
        if i not in positions:
            task.nonconst_residue_task(i).prevent_repacking()
    ro.protocols.minimization_packing.PackRotamersMover(score,task).apply(candidate)
    assert candidate.sequence() == pose.sequence()
    save = output/tag
    save.mkdir(exist_ok=True)
    candidate.dump_pdb(str(save/'model.pdb'))
    final = read(save)
    metrics, contacts, overlap = inspect(final)
    selected = set(selected)
    maximum_shift = max(float(np.linalg.norm(atom.coord-final[chain.id][residue.id][atom.name].coord))
                        for chain in initial for residue in chain for atom in residue
                        if atom.element not in ('H','D') and atom.name in final[chain.id][residue.id]
                        and ((chain.id,residue.id[1]) not in selected or atom.name in ('N','CA','C','O')))
    assert maximum_shift < 0.01, maximum_shift
    all_rows[tag] = dict(**metrics, neighbor_contacts_retained=len(contacts&raw_contacts),
                         neighbor_contacts_denominator=len(raw_contacts),new_hard=sorted(overlap-raw_hard),
                         removed_hard=sorted(raw_hard-overlap),fixed_atom_max_shift_A=maximum_shift,
                         selected=sorted(selected),raw_REF2015=float(score(pose)),
                         repacked_REF2015=float(score(candidate)))
(output/'mechanism-summary.json').write_text(json.dumps(
    dict(tool=prs.version(),score='ref2015',method='PackRotamersMover, only specified side chains unlocked', rows=all_rows),
    indent=2, allow_nan=False)+'\n')
print(json.dumps({k:(v['min_crosschain_heavy_A'],v['neighbor_contacts_retained']) for k,v in all_rows.items()}))

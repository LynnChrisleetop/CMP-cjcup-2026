from pathlib import Path
from Bio.PDB import PDBParser
import json
import numpy as np
from pyrosetta import rosetta,create_score_function,init,pose_from_pdb,version
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
directory=work/'alternate72-rotamer-diagnostic'
directory.mkdir(exist_ok=True)
pdb=PDBParser(QUIET=True)
source=work/'alternate72-diagnostic-raw.pdb'

def stats(path):
    model=pdb.get_structure('placement',path)[0]
    binder=[a for a in model['D'].get_atoms() if a.element not in ('H','D')]
    allpairs=set()
    errors=[]
    minimum=float('inf')
    for c in 'ABC':
        atoms=[a for a in model[c].get_atoms() if a.element not in ('H','D')]
        ds=cdist([a.coord for a in binder],[a.coord for a in atoms])
        minimum=min(minimum,float(ds.min()))
        allpairs.update((c,atoms[j].parent.id[1],binder[i].parent.id[1]) for i,j in zip(*(ds<4.5).nonzero()))
        for i,j in zip(*(ds<1.5).nonzero()):
            a,b=binder[i],atoms[j]
            errors.append(dict(binder=[a.parent.id[1],a.parent.resname,a.name],
                               target=[c,b.parent.id[1],b.parent.resname,b.name],distance=float(ds[i,j])))
    return minimum,allpairs,errors

init('-constant_seed -jran 1341 -mute all -no_fconfig')
sf=create_score_function('ref2015')
pose=pose_from_pdb(str(source))
def xyz(pose,i,a):
    v=pose.residue(i).xyz(a)
    return np.array([v.x,v.y,v.z])

orig_min,original,raw=stats(source)
report=[]
for label,selected in [('K62',[62]),('I65',[65]),('K62_and_I65',[62,65])]:
    selected={pose.pdb_info().pdb2pose('D',i) for i in selected}
    assert 0 not in selected
    clone=pose.clone()
    task=rosetta.core.pack.task.TaskFactory.create_packer_task(clone)
    task.restrict_to_repacking()
    for i in range(1,clone.size()+1):
        if i not in selected:
            task.nonconst_residue_task(i).prevent_repacking()
    rosetta.protocols.minimization_packing.PackRotamersMover(sf,task).apply(clone)
    backbone_shift=max(float(np.linalg.norm(xyz(clone,i,'CA')-xyz(pose,i,'CA'))) for i in range(1,pose.size()+1))
    assert backbone_shift<=1e-5 and clone.sequence()==pose.sequence()
    path=directory/(label+'.pdb')
    clone.dump_pdb(str(path))
    closest,contacts,errors=stats(path)
    report.append(dict(arm=label,min_heavy_A=closest,hard_collisions=errors,retained=len(contacts&original),
                       original_contacts=len(original),new_contacts=len(contacts-original),backbone_shift_A=backbone_shift))
out=dict(tool=version(),raw_min_heavy_A=orig_min,raw_hard_collision=raw,arms=report,scope='frozen target and binder backbone, no sequence changes')
(directory/'report.json').write_text(json.dumps(out,indent=2)+'\n')
for row in report:print(row,flush=True)

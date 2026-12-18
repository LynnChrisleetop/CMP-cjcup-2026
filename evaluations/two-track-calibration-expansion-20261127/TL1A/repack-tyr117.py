from pathlib import Path
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import json
import numpy as np
from pyrosetta import rosetta,create_score_function,init,pose_from_pdb,version

work=Path(__file__).resolve().parent
store=work/'tyr117-target-only'
store.mkdir(exist_ok=True)
source=work/'archive-complex/inference/seed112'
matched=json.loads((work/'seed112-paired-overlap.json').read_text())
parser=PDBParser(QUIET=True)
init('-constant_seed -jran 11742 -mute all -no_fconfig')
sf=create_score_function('ref2015')
def read(p):
    return parser.get_structure('t',p)[0]
def inspect(m):
    a=[x for x in m['D'].get_atoms() if x.element not in ('H','D')]
    b=[x for ch in 'ABC' for x in m[ch].get_atoms() if x.element not in ('H','D')]
    d=cdist([x.coord for x in a],[x.coord for x in b])
    keys=lambda x:(x.parent.parent.id,x.parent.id[1],x.name)
    raw={(keys(a[i]),keys(b[j])) for i,j in zip(*(d<1.5).nonzero())}
    contacts={(a[i].parent.id[1],b[j].parent.parent.id,b[j].parent.id[1]) for i,j in zip(*(d<4.5).nonzero())}
    return float(d.min()),raw,contacts
def xyz(m,i,atom):
    pos=m.residue(i).xyz(atom)
    return np.array([pos.x,pos.y,pos.z])
out={}
for family,case in matched.items():
    if family not in ('tail72','alt80'):continue
    site=case['variant']['overlaps'][0]['binder_sites']
    pos,aa,atom=site
    for role,entry in case.items():
        ident=entry['candidate_id']
        path=source/ident/'model.pdb'
        m=read(path)
        target_chain=min('ABC',key=lambda c:np.linalg.norm(m[c][117]['OH'].coord-m['D'][pos][atom].coord))
        pose=pose_from_pdb(str(path))
        chosen=pose.pdb_info().pdb2pose(target_chain,117)
        assert chosen>0
        q=pose.clone()
        task=rosetta.core.pack.task.TaskFactory.create_packer_task(q)
        task.restrict_to_repacking()
        for i in range(1,q.size()+1):
            if i!=chosen:task.nonconst_residue_task(i).prevent_repacking()
        rosetta.protocols.minimization_packing.PackRotamersMover(sf,task).apply(q)
        shift=max(float(np.linalg.norm(xyz(pose,i,'CA')-xyz(q,i,'CA'))) for i in range(1,q.size()+1))
        assert shift<=1e-5 and q.sequence()==pose.sequence()
        native_d,native_x,native_pairs=inspect(m)
        file=store/f'{ident}.pdb'
        q.dump_pdb(str(file))
        repaired=read(file)
        final_d,final_x,final_pairs=inspect(repaired)
        focus=float(np.linalg.norm(repaired[target_chain][117]['OH'].coord-repaired['D'][pos][atom].coord))
        row=dict(family=family,role=role,closest_before_A=native_d,closest_repacked_A=final_d,
                 original_hards=len(native_x),final_hards=len(final_x),new_pairs=sorted(final_x-native_x),
                 mapped_raw_target=target_chain,focus_distance_A=focus,
                 retained_contacts=len(native_pairs&final_pairs),original_contacts=len(native_pairs),
                 retained_neighbor_contacts=sum(1 for x in native_pairs&final_pairs if x[1]==target_chain),
                 original_neighbor_contacts=sum(1 for x in native_pairs if x[1]==target_chain),
                 ca_shift_A=shift,reference_only=True,source=str(path),repacked_model=str(file))
        out[ident]=row
        print(ident,{k:v for k,v in row.items() if k not in ('source','repacked_model')},flush=True)
(store/'report.json').write_text(json.dumps(dict(method=version(),model='REF2015 only referenced Tyr117 unlocked',results=out),indent=2)+'\n')

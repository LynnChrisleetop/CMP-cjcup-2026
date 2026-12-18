from pathlib import Path
import sys
from scipy.spatial.distance import cdist

work = Path(__file__).resolve().parent
evaluations = work.parents[1]
sys.path.insert(0,str(evaluations/'two-track-surface-direction-20261126'))
import common as c

control = 'tl_prospective_fixed_2'
rows = c.read(work/'model-records.json')
lookup = {(r['profile'],r['seed']):r for r in rows if r['id']==control}
seq = c.read(work/'history/inference/inputs/sequences.json')[control]
reference_folder = evaluations/lookup[('history',84)]['source']
_,reference = c.observation(reference_folder,'TL1A',control,84,'history',seq)
report = {}
for profile in ('history','paper_schedule'):
    row = lookup[(profile,85)]
    folder=evaluations/row['source']
    parsed,coordinates=c.observation(folder,'TL1A',control,85,profile,seq)
    model=c.load_model(folder/'model.pdb')
    binder=[a for a in model['D'].get_atoms() if a.element not in ('H','D')]
    contacts=[]
    for chain in 'ABC':
        atoms=[a for a in model[chain].get_atoms() if a.element not in ('H','D')]
        distances=cdist([a.coord for a in binder],[a.coord for a in atoms])
        for i,j in zip(*(distances<1.5).nonzero()):
            a,b=binder[i],atoms[j]
            contacts.append(dict(binder=[a.parent.id[1],a.parent.resname,a.name],target=[chain,b.parent.id[1],b.parent.resname,b.name],distance_A=float(distances[i,j])))
    report[profile] = dict(pae=parsed['contact_PAE'],pose_to_fixed_2_history84=c.design_pose(reference,coordinates,'TL1A'),
                           scores=parsed['scores'],crosschain_heavy_hard_pair=contacts,model_sha256=parsed['model_sha256'])
c.dump(work/'control-zero-audit.json',report)
for profile,data in report.items():
    pose=data['pose_to_fixed_2_history84']
    print(profile,pose['binder_rmsd_A'],pose['jaccard'],data['crosschain_heavy_hard_pair'])

import json
import os
from pathlib import Path
import numpy as np
import pyrosetta as prs
from pyrosetta import rosetta as ro

here=Path(__file__).resolve().parent
ev=here.parents[2]
rt=ev/'two-track-calibration-20261125/TL1A-interface/inference/seed62'
sources={
  'fixed_2':rt/'tl_prospective_fixed_2/model.pdb',
  'a53e':rt/'tl_fixed2_next_a53e/model.pdb',
  'a53q':rt/'tl_fixed2_next_a53q/model.pdb',
  'followup_1':ev/'two-track-symmetry-review-20261125/TL1A/refold/seed59/tl1a_surface_followup_1/model.pdb'
}
os.environ['OPENBLAS_NUM_THREADS']='2'
prs.init('-constant_seed -jran 1259 -mute all -no_fconfig')
sf=prs.create_score_function('ref2015')
sf_r=sf.clone()
sf_r.set_weight(ro.core.scoring.coordinate_constraint, 2.0)

def xyz(r,name):
    z=r.xyz(name)
    return np.array([z.x,z.y,z.z],dtype=float)

def structural(pose):
    p=pose.pdb_info()
    d=[i for i in range(1,pose.size()+1) if p.chain(i)=='D']
    t=[i for i in range(1,pose.size()+1) if p.chain(i) in 'ABC']
    atom=lambda i,k: pose.residue(i).xyz(k)
    def all_atoms(indices):
        result=[]
        for i in indices:
            r=pose.residue(i)
            for k in range(1,r.nheavyatoms()+1):
                a=atom(i,k)
                result.append((i,r.atom_name(k).strip(),(a.x,a.y,a.z)))
        return result
    x,y=all_atoms(d),all_atoms(t)
    xx,yy=np.array([a[2] for a in x]),np.array([a[2] for a in y])
    norms=((xx[:,None,:]-yy[None,:,:])**2).sum(axis=2)
    contacts={key:len(set(y[j][0] for i,j in zip(*np.where(norms<25)) if p.chain(y[j][0])==key)) for key in 'ABC'}
    clashes=[{'binder_res':p.number(x[i][0]),'binder_atom':x[i][1],'target_chain':p.chain(y[j][0]),
             'target_res':p.number(y[j][0]),'target_atom':y[j][1],'A':round(float(norms[i,j]**0.5),4)}
             for i,j in zip(*np.where(norms<1.5**2))]
    pair=float(np.linalg.norm(xyz(pose.residue(p.pdb2pose('D',55)),'CB')-xyz(pose.residue(p.pdb2pose('C',117)),'OH')))
    return {'pair_C117OH_D55CB_A':pair,'target_residue_contacts_5A':contacts,
            'hard_clashes_lt_1p5A':clashes,'fa_rep':pose.energies().total_energies()[ro.core.scoring.fa_rep]}

def evaluate(pose, mode, source):
    p=pose.pdb_info()
    p1=pose.clone()
    move=ro.core.kinematics.MoveMap()
    task=ro.core.pack.task.TaskFactory.create_packer_task(p1)
    task.restrict_to_repacking()
    foci={'C':[114,115,116,117,118,119,120],'D':[50,51,52,53,54,55,56,57,58,59]}
    flexible={p.pdb2pose(c,i) for c,ids in foci.items() for i in ids}
    # Include side chains from immediate contact neighbors using starting atom coordinates.
    xyz1=xyz(pose.residue(p.pdb2pose('D',55)),'CB')
    xyz2=xyz(pose.residue(p.pdb2pose('C',117)),'OH')
    selection=[]
    saved={}
    for i in range(1,pose.size()+1):
        r=pose.residue(i)
        ca=xyz(r,'CA')
        if i in flexible or min(np.linalg.norm(ca-xyz1),np.linalg.norm(ca-xyz2))<=6:
            selection.append(i)
            move.set_chi(i,True)
        else:
            task.nonconst_residue_task(i).prevent_repacking()
        if mode=='backbone' and i in flexible:
            move.set_bb(i,True)
            saved[i]=ca
            atid=ro.core.id.AtomID(r.atom_index('CA'),i)
            ref=ro.core.id.AtomID(pose.residue(1).atom_index('CA'),1)
            c=ro.core.scoring.constraints.CoordinateConstraint(atid,ref,r.xyz('CA'),ro.core.scoring.func.HarmonicFunc(0.,0.30))
            p1.add_constraint(c)
    if mode!='raw':
        repack=ro.protocols.minimization_packing.PackRotamersMover(sf, task)
        repack.apply(p1)
        minim=ro.protocols.minimization_packing.MinMover(move,sf_r if mode=='backbone' else sf,'lbfgs_armijo_nonmonotone',0.02,True)
        minim.max_iter(150)
        minim.apply(p1)
    s=sf(p1)
    scores=structural(p1)
    scores.update({'model':source,'mode':mode,'total_REU':s,
                   'modified_bb_CA_max_A':float(max((np.linalg.norm(xyz(p1.residue(i),'CA')-v) for i,v in saved.items()),default=0.)),
                   'CA_rmsd_A':float(np.sqrt(np.mean([np.square(xyz(pose.residue(i),'CA')-xyz(p1.residue(i),'CA')).sum() for i in range(1,pose.size()+1)]))),
                   'sidechain_neighborhood':[(p.chain(i),p.number(i)) for i in selection] if mode!='raw' else [],
                   'original_sequence_unchanged':p1.sequence()==pose.sequence()})
    p1.dump_pdb(str(here/f'{source}-{mode}.pdb'))
    return scores

result={'schema':'TL1A-local-geometric-diagnostic-v1','score_scope':'in-model sensitivity only; distances use complete heavy atoms, no binding inference',
        'ros_version':prs.version(),'sources':{n:str(p) for n,p in sources.items()},'results':[]}
for label,path in sources.items():
    pose=prs.pose_from_pdb(str(path))
    assert pose.size()==620
    for mode in ['raw','repack','backbone']:
        r=evaluate(pose,mode,label)
        if mode=='raw' and label in ('a53e','a53q'):
            assert abs(r['pair_C117OH_D55CB_A']-{'a53e':1.075,'a53q':1.339}[label])<0.005
        print(label,mode, r['pair_C117OH_D55CB_A'], len(r['hard_clashes_lt_1p5A']),r['modified_bb_CA_max_A'],flush=True)
        result['results'].append(r)
        q=here/'diagnosis.json.tmp'
        q.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        q.replace(here/'diagnosis.json')

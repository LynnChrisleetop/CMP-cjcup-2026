from pathlib import Path
import json,datetime,traceback
import numpy as np
import pyrosetta as pr
from pyrosetta.rosetta.core.kinematics import MoveMap
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.core.pack.task import TaskFactory
from pyrosetta.rosetta.core.pack.task.operation import RestrictToRepacking,OperateOnResidueSubset,PreventRepackingRLT
from pyrosetta.rosetta.core.select.residue_selector import ResidueIndexSelector,NotResidueSelector
r=Path(__file__).resolve().parent
def status(s,**kw):(r/'refinement-status.json').write_text(json.dumps({'stage':s,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 status('running')
 pr.init('-mute all -constant_seed -jran 218220')
 pose=pr.pose_from_pdb(str(r/'experimental_target_transferred_binder.pdb'));start=pose.clone()
 assert pose.total_residue()==572
 assert pose.sequence()[-80:]==(r/'sequence.txt').read_text().strip()
 def atoms(p,binder):
  return np.array([list(p.residue(i).xyz(a)) for i in range(1,p.total_residue()+1) if (p.pdb_info().chain(i)=='D')==binder for a in range(1,p.residue(i).nheavyatoms()+1)])
 def geometry(p):
  d=np.linalg.norm(atoms(p,False)[:,None]-atoms(p,True)[None,:],axis=-1)
  return {'min_heavy_distance_A':float(d.min()),'pairs_under1_5A':int((d<1.5).sum())}
 b=atoms(pose,True);selected=[]
 for i in range(1,pose.total_residue()+1):
  rr=pose.residue(i);a=np.array([list(rr.xyz(k)) for k in range(1,rr.nheavyatoms()+1)])
  if pose.pdb_info().chain(i)=='D' or np.linalg.norm(a[:,None]-b[None,:],axis=-1).min()<6:selected.append(i)
 mm=MoveMap();mm.set_bb(False);mm.set_chi(False);mm.set_jump(False)
 for i in selected:mm.set_chi(i,True)
 selector=ResidueIndexSelector(','.join(map(str,selected)))
 tf=TaskFactory();tf.push_back(RestrictToRepacking());tf.push_back(OperateOnResidueSubset(PreventRepackingRLT(),NotResidueSelector(selector)))
 score=pr.get_fa_scorefxn();before=geometry(pose);energy_before=float(score(pose))
 relax=FastRelax(score,2);relax.set_movemap(mm);relax.set_task_factory(tf);relax.max_iter(100);relax.min_type('lbfgs_armijo_nonmonotone');relax.apply(pose)
 delta=max((pose.residue(i).xyz('CA')-start.residue(i).xyz('CA')).norm() for i in range(1,573));assert delta<1e-4,delta
 assert pose.sequence()==start.sequence()
 pose.dump_pdb(str(r/'experimental_target_sidechain_refined.pdb'))
 result={'before':before,'after':geometry(pose),'max_CA_displacement_A':delta,'sequence_unchanged':True,'repacked_residues':selected,'score_before_REU':energy_before,'score_after_REU':float(score(pose)),'note':'Backbones and rigid-body pose fixed. Rosetta energy is not a measured affinity or independent binding validation.'}
 (r/'sidechain-refinement.json').write_text(json.dumps(result,indent=2));status('complete',result=result);print(json.dumps(result),flush=True)
except BaseException as e:status('failed',error=str(e),traceback=traceback.format_exc());raise

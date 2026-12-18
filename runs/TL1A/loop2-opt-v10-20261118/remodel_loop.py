from pathlib import Path
import json,datetime,traceback
import numpy as np
import pyrosetta as pr
from pyrosetta.rosetta.protocols.loops import Loop,Loops,fold_tree_from_loops
from pyrosetta.rosetta.core.kinematics import FoldTree
from pyrosetta.rosetta.protocols.loops.loop_closure.kinematic_closure import KinematicMover
from pyrosetta.rosetta.protocols.simple_moves import MutateResidue
from pyrosetta.rosetta.protocols.minimization_packing import PackRotamersMover
from pyrosetta.rosetta.core.pack.task import TaskFactory
from pyrosetta.rosetta.core.pack.task.operation import RestrictToRepacking,OperateOnResidueSubset,PreventRepackingRLT
from pyrosetta.rosetta.core.select.residue_selector import ResidueIndexSelector,NotResidueSelector
r=Path(__file__).resolve().parent;root=r.parent
def state(s,**kw):(r/'remodel-status.json').write_text(json.dumps({'stage':s,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 pr.init('-mute all -constant_seed -jran 2181010')
 score=pr.get_fa_scorefxn()
 sources={'d20_v8_03':{'OF3':root/'design2_0-interface-opt-v8-20261118/refine_v8_03/sidechain_refined.pdb','AF2':r/'prepare_v8_AF2/sidechain_refined.pdb'},'d20_v9_02':{'OF3':root/'af2-standard-msa-v9-20261118/references/of3_v9_02_seed42.pdb','AF2':root/'af2-standard-msa-v9-20261118/refine_v9_02_model4/sidechain_refined.pdb'}}
 items=json.loads((r/'selection-proposed.json').read_text())
 allrows=[x for x in json.loads((r/'remodel-results.json').read_text()) if x['successful']>0]
 for item in items:
  for source,path in sources[item['parent']].items():
   if any(x['id']==item['id'] and x['source']==source for x in allrows):continue
   state('remodeling',candidate=item['id'],source=source)
   pose=pr.pose_from_pdb(str(path));assert pose.total_residue()==572
   change=int(item['mutation'][1:-1]);MutateResidue(492+change,'PRO').apply(pose)
   assert pose.sequence()[-80:]==item['sequence']
   start,end,cut=544,550,547
   loops=Loops();loops.add_loop(Loop(start,end,cut))
   tree=FoldTree();fold_tree_from_loops(pose,loops,tree);pose.fold_tree(tree)
   outside=[(i,a) for i in range(1,573) if not start<=i<=end for a in ['N','CA','C','O']]
   fixed=np.array([list(pose.residue(i).xyz(a)) for i,a in outside])
   kic=KinematicMover();kic.set_pivots(start,547,end);kic.set_sample_nonpivot_torsions(True);kic.set_vary_bondangles(False);kic.set_rama_check(True);kic.set_hardsphere_bump_check(True);kic.set_idealize_loop_first(True);kic.set_temperature(1.0);kic.set_sfxn(score)
   tf=TaskFactory();tf.push_back(RestrictToRepacking());tf.push_back(OperateOnResidueSubset(PreventRepackingRLT(),NotResidueSelector(ResidueIndexSelector(','.join(map(str,range(start,end+1)))))))
   pack=PackRotamersMover(score);pack.task_factory(tf)
   successful=[];rejects={'kic_failed':0,'bond_length':0,'clash':0}
   for trial in range(64):
    candidate=pose.clone();kic.apply(candidate)
    if not kic.last_move_succeeded():rejects['kic_failed']+=1;continue
    delta=float(np.linalg.norm(np.array([list(candidate.residue(i).xyz(a)) for i,a in outside])-fixed,axis=1).max())
    if delta>0.01:raise RuntimeError(f'Outside backbone moved {delta}')
    pack.apply(candidate);energy=float(score(candidate))
    bond_lengths=[float((candidate.residue(i).xyz('C')-candidate.residue(i+1).xyz('N')).norm()) for i in range(start-1,end+1)]
    if not all(1.15<x<1.5 for x in bond_lengths):rejects['bond_length']+=1;continue
    atoms=[(i,a,np.array(list(candidate.residue(i).xyz(a)))) for i in range(493,573) for a in range(1,candidate.residue(i).nheavyatoms()+1)]
    count=0;nearest=99.
    for i,a,x in atoms:
     if not start<=i<=end:continue
     for j,bb,y in atoms:
      if abs(i-j)<=1:continue
      distance=float(np.linalg.norm(x-y));nearest=min(nearest,distance);count+=distance<1.5
    if count:rejects['clash']+=1;continue
    entry={'trial':trial,'outside_backbone_max_displacement_A':delta,'loop_CN_bond_lengths_A':bond_lengths,'nonadjacent_loop_min_heavy_distance_A':nearest,'nonadjacent_loop_severe_clashes':count,'total_REU_not_affinity':energy,'loop_residue_energy_REU':sum(candidate.energies().residue_total_energy(i) for i in range(start,end+1)),'loop_phi_psi':[[candidate.phi(i),candidate.psi(i)] for i in range(start,end+1)]}
    dest=r/'remodeled'/item['id']/source;dest.mkdir(parents=True,exist_ok=True)
    entry['pdb']=str(dest/f'trial_{trial:03d}.pdb');candidate.dump_pdb(entry['pdb']);successful.append(entry)
    if len(successful)>=6:break
   row={'id':item['id'],'source':source,'attempts':trial+1,'rejections':rejects,'successful':len(successful),'models':successful}
   allrows.append(row);(r/'remodel-results.json').write_text(json.dumps(allrows,indent=2));print(item['id'],source,'accepted',len(successful),'of',trial+1,flush=True)
 state('complete',cases=len(allrows))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

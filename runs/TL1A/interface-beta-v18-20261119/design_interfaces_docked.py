
from pathlib import Path
import sys,json,time,traceback,os
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from Bio.SeqUtils import seq3
from Bio.PDB import PDBParser, ShrakeRupley
import pyrosetta
from pyrosetta import rosetta as R
root=Path(__file__).resolve().parent
idx=int(sys.argv[1]);parents=json.loads((root/'parents.json').read_text());parent=parents[idx]
out=root/'docked'/parent['backbone_id'];out.mkdir(parents=True,exist_ok=True)
pyrosetta.init('-mute all -ex1 -ex2aro -use_input_sc -constant_seed -jran '+str(1800+idx))
sf=pyrosetta.get_fa_scorefxn()
def coords(p,inds,atoms=('CA',)):
 return np.array([[p.residue(i).xyz(a).x,p.residue(i).xyz(a).y,p.residue(i).xyz(a).z] for i in inds for a in atoms])
def measure(p):
 iam=R.protocols.analysis.InterfaceAnalyzerMover()
 iam.set_interface(R.core.pose.DockingPartners.docking_partners_from_string('ABC_D'));iam.set_scorefunction(sf)
 iam.set_pack_separated(True);iam.set_pack_input(False)
 iam.set_compute_interface_sc(True);iam.set_compute_interface_delta_hbond_unsat(True)
 iam.apply(p);data=iam.get_all_data()
 return {'dG_REU':float(iam.get_interface_dG()),'total_interface_dSASA_A2':float(iam.get_interface_delta_sasa()),'shape_complementarity':float(data.sc_value),'delta_unsatisfied_Hbonds':float(iam.get_interface_delta_hbond_unsat()),'interface_Hbonds':float(data.interface_hbonds),'total_score_REU':float(sf(p))}
def pack(p,design,iface_b,iface_t):
 task=pyrosetta.standard_packer_task(p)
 task.or_include_current(True)
 allowed=R.utility.vector1_bool()
 for aa in 'ACDEFGHIKLMNPQRSTVWY':allowed.append(aa not in 'CGP')
 for i in range(1,p.total_residue()+1):
  t=task.nonconst_residue_task(i)
  if i in iface_b and design and p.residue(i).name1() not in 'GP':
   t.restrict_absent_canonical_aas(allowed)
  elif i in iface_b or i in iface_t:t.restrict_to_repacking()
  else:t.prevent_repacking()
 R.protocols.minimization_packing.PackRotamersMover(sf,task).apply(p)
 mm=R.core.kinematics.MoveMap();mm.set_bb(False);mm.set_jump(False);mm.set_chi(False)
 for i in set(iface_b)|set(iface_t):mm.set_chi(i,True)
 mover=R.protocols.minimization_packing.MinMover(mm,sf,'lbfgs_armijo_nonmonotone',.01,True)
 mover.max_iter(100);mover.apply(p)
def status(stage,**kw):(out/'status.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2))
try:
 status('initializing')
 p=pyrosetta.pose_from_pdb(parent['backbone'])
 binder=[i for i in range(1,p.total_residue()+1) if p.pdb_info().chain(i)=='D']
 targets=[i for i in range(1,p.total_residue()+1) if p.pdb_info().chain(i)!='D']
 assert len(binder)==80 and len(targets)==492
 for i,aa in zip(binder,parent['sequence']):
  if p.residue(i).name1()!=aa:R.protocols.simple_moves.MutateResidue(i,seq3(aa).upper()).apply(p)
 pack(p,False,binder,targets)
 original=coords(p,binder);tca=coords(p,targets)
 dist=cdist(original,tca);iface_b=[binder[i] for i in range(80) if dist[i].min()<9]
 p.dump_pdb(str(out/'parent-sequence.pdb'))
 structure=PDBParser(QUIET=True).get_structure('parent',out/'parent-sequence.pdb')
 model=structure[0]
 for chain in list(model):
  if chain.id!='D':model.detach_child(chain.id)
 ShrakeRupley(n_points=200).compute(structure,level='R')
 exposed={binder[k] for k,res in enumerate(model['D']) if res.sasa>=20.0}
 iface_b=[i for i in iface_b if i in exposed]
 (out/'mutable-site-audit.json').write_text(json.dumps({'positions':[binder.index(i)+1 for i in iface_b],'criterion':'parent monomer residue SASA >=20 A2 and target CA distance <9 A; Gly/Pro not redesigned','residue_SASA':[float(res.sasa) for res in model['D']]},indent=2))
 iface_t=[targets[j] for j in range(len(targets)) if dist[:,j].min()<9]
 # Only solvent-side interface positions are mutable; close target-facing CA is proxy, core conservation separately checked.
 center=original.mean(0);surface=tca[dist.min(0)<7].mean(0)
 inward=surface-center;inward/=np.linalg.norm(inward)
 axis=original[-1]-original[0];tangent=axis-inward*np.dot(axis,inward);tangent/=np.linalg.norm(tangent)
 baseline=p.clone();pack(baseline,False,iface_b,iface_t)
 baseline.dump_pdb(str(out/'parent-repacked.pdb'))
 bm=measure(baseline);(out/'parent-metrics.json').write_text(json.dumps(bm,indent=2))
 rows=[]
 for j,(depth,shift,angle) in enumerate([(0,0,0),(.4,0,0),(.4,0,10),(.4,0,-10),(0,1,10),(0,-1,-10),(.4,0,20),(.4,0,-20)],1):
  sid=f'v18_b{idx+1}_d{j}';status('designing',id=sid)
  q=p.clone();delta=inward*depth+tangent*shift
  rotation=Rotation.from_rotvec(tangent*np.deg2rad(angle)).as_matrix()
  for i in binder:
   for a in range(1,q.residue(i).natoms()+1):
    v=q.residue(i).xyz(a);xyz=(np.array([v.x,v.y,v.z])-center)@rotation.T+center+delta
    q.set_xyz(R.core.id.AtomID(a,i),R.numeric.xyzVector_double_t(*xyz))
  mind=float(cdist(coords(q,binder,('N','CA','C','O')),coords(q,targets,('N','CA','C','O'))).min())
  if mind<1.8:
   rows.append({'id':sid,'rejected':'pre-design backbone clash','minimum_backbone_distance_A':mind});continue
  pack(q,True,iface_b,iface_t)
  jump=q.num_jump()
  assert q.fold_tree().downstream_jump_residue(jump)==binder[0]
  for cycle in range(2):
   mm=R.core.kinematics.MoveMap();mm.set_bb(False);mm.set_chi(False);mm.set_jump(False);mm.set_jump(jump,True)
   for i in iface_b+iface_t:mm.set_chi(i,True)
   mover=R.protocols.minimization_packing.MinMover(mm,sf,'lbfgs_armijo_nonmonotone',.001,True);mover.max_iter(200);mover.apply(q)
   pack(q,True,iface_b,iface_t)
  seq=''.join(q.residue(i).name1() for i in binder)
  mutations=[k+1 for k,(a,b) in enumerate(zip(parent['sequence'],seq)) if a!=b]
  assert all(binder[k-1] in iface_b for k in mutations)
  assert np.max(np.abs(coords(q,targets)-tca))<1e-5
  assert np.max(np.abs(cdist(coords(q,binder),coords(q,binder))-cdist(original,original)))<1e-3
  path=out/(sid+'.pdb');q.dump_pdb(str(path));m=measure(q)
  row={'id':sid,'parent_id':parent['id'],'backbone_id':parent['backbone_id'],'geometry_condition':parent['geometry_condition'],'sequence':seq,'backbone':str(path),'context':'interface_Rosetta','approach_A':depth,'lateral_A':shift,'initial_tilt_degrees':angle,'rigid_body_minimization':True,'mutable_positions':[binder.index(i)+1 for i in iface_b],'mutated_positions':mutations,'backbone_CA_displacement_A':float(np.sqrt(np.mean(np.sum((coords(q,binder)-original)**2,axis=1)))),'minimum_backbone_distance_A':mind,'metrics':m,'parent_metrics':bm}
  rows.append(row);(out/'results.json').write_text(json.dumps(rows,indent=2));print(sid,json.dumps(m),flush=True)
 (out/'results.json').write_text(json.dumps(rows,indent=2));status('complete',designs=len(rows))
except BaseException as e:status('failed',error=str(e),traceback=traceback.format_exc());raise

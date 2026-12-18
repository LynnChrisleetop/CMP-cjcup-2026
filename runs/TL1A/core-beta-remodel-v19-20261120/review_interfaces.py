from pathlib import Path
import json,os,time,traceback
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
import numpy as np
from Bio.SeqUtils import seq3
import pyrosetta
from pyrosetta import rosetta as R
root=Path(__file__).resolve().parent
pyrosetta.init('-mute all -ex1 -ex2aro -use_input_sc -constant_seed -jran 1920')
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
try:
 deadline=time.time()+7200
 while not (root/'selected-complex.json').exists():
  st=json.loads((root/'pipeline-status.json').read_text()) if (root/'pipeline-status.json').exists() else {}
  if st.get('stage') in ['no_geometry_pass','no_fold_pass','failed']:raise RuntimeError('Upstream did not yield candidate: '+str(st))
  if time.time()>deadline:raise TimeoutError('Waiting fold screen')
  time.sleep(15)
 selected=json.loads((root/'selected-complex.json').read_text())
 parents={x['backbone_id']:x for x in json.loads((root/'parents-v2.json').read_text())}
 out=root/'interface-review';out.mkdir(exist_ok=True);rows=[];cache={}
 def prepare(path,seq,dest):
  p=pyrosetta.pose_from_pdb(str(path))
  binder=[i for i in range(1,p.total_residue()+1) if p.pdb_info().chain(i)=='D']
  target=[i for i in range(1,p.total_residue()+1) if p.pdb_info().chain(i)!='D']
  assert len(binder)==80 and len(target)==492
  before=coords(p,binder+target)
  for i,aa in zip(binder,seq):
   if p.residue(i).name1()!=aa:R.protocols.simple_moves.MutateResidue(i,seq3(aa).upper()).apply(p)
  pack(p,False,binder,target)
  assert np.max(np.abs(coords(p,binder+target)-before))<1e-4
  p.dump_pdb(str(dest));return measure(p)
 for x in selected:
  parent=parents[x['parent_backbone']]
  if parent['backbone_id'] not in cache:
   cache[parent['backbone_id']]=prepare(parent['input_pdb'],parent['sequence'],out/(parent['backbone_id']+'_parent.pdb'))
  metrics=prepare(x['backbone'],x['sequence'],out/(x['id']+'_repacked.pdb'))
  rows.append({'id':x['id'],'parent_id':parent['id'],'parent_backbone':parent['backbone_id'],'metrics':metrics,'parent_metrics':cache[parent['backbone_id']],'protocol':'matched whole-complex fixed-sequence repacking and chi minimization; fixed backbones; ref2015; dSASA total both sides; no affinity claim'})
  (root/'interface-review.json').write_text(json.dumps(rows,indent=2));print(x['id'],metrics,flush=True)
 (root/'interface-review-status.json').write_text(json.dumps({'stage':'complete','candidates':len(rows)}))
except BaseException as e:
 (root/'interface-review-status.json').write_text(json.dumps({'stage':'failed','error':str(e),'traceback':traceback.format_exc()}));raise


from pathlib import Path
import sys,json,time,traceback,numpy as np
from scipy.spatial.distance import cdist
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from polar_utils import pyrosetta,R,sf,coords,pack,measure,hbonds
r=Path(__file__).resolve().parent;shard=int(sys.argv[1]);case=next(x for x in json.loads((r/'cases.json').read_text()) if x['case_id']=='qe_zero')
out=r/'direct-polar';out.mkdir(exist_ok=True)
def state(stage,**kw):(r/f'direct-polar-status-{shard}.json').write_text(json.dumps({'stage':stage,'time':time.time(),**kw},indent=2))
def metric(p):
 m=measure(p);m.update(hbonds(p,case['requested_polar_sites']))
 bx=np.array([[p.residue(i).xyz(a).x,p.residue(i).xyz(a).y,p.residue(i).xyz(a).z] for i in binder for a in range(1,p.residue(i).nheavyatoms()+1)])
 gly=[p.residue(i).xyz('ND2') for i in target if p.pdb_info().number(i)+87 in [133,229] and p.residue(i).has('ND2')]
 m['minimum_glycosite_ND2_A']=min(float(np.linalg.norm(bx-np.array([v.x,v.y,v.z]),axis=1).min()) for v in gly)
 m['minimum_interchain_backbone_A']=float(cdist(coords(p,binder,('N','CA','C','O')),coords(p,target,('N','CA','C','O'))).min())
 return m
def atom(p,c,res,name):return R.core.id.AtomID(p.residue(p.pdb_info().pdb2pose(c,res)).atom_index(name),p.pdb_info().pdb2pose(c,res))
def polar_constraint(p,donor,acceptor):
 di=donor.rsd();da=donor.atomno();ai=acceptor.rsd();aa=acceptor.atomno()
 hydrogens=[i for i in range(p.residue(di).nheavyatoms()+1,p.residue(di).natoms()+1) if p.residue(di).atom_base(i)==da]
 assert hydrogens
 hi=min(hydrogens,key=lambda h:(p.residue(di).xyz(h)-p.residue(ai).xyz(aa)).norm())
 hid=R.core.id.AtomID(hi,di);base=R.core.id.AtomID(p.residue(ai).atom_base(aa),ai)
 p.add_constraint(R.core.scoring.constraints.AtomPairConstraint(donor,acceptor,R.core.scoring.func.HarmonicFunc(2.9,.35)))
 p.add_constraint(R.core.scoring.constraints.AngleConstraint(donor,hid,acceptor,R.core.scoring.func.HarmonicFunc(float(np.pi),.25)))
 p.add_constraint(R.core.scoring.constraints.AngleConstraint(donor,acceptor,base,R.core.scoring.func.HarmonicFunc(float(2*np.pi/3),.35)))
try:
 state('initializing')
 base=pyrosetta.pose_from_pdb(case['base_pdb']);binder=[i for i in range(1,base.total_residue()+1) if base.pdb_info().chain(i)=='D'];target=[i for i in range(1,base.total_residue()+1) if base.pdb_info().chain(i)!='D']
 assert len(binder)==80
 pack(base,False,binder,target);baseline=metric(base);(out/f'parent-metrics-{shard}.json').write_text(json.dumps(baseline,indent=2))
 original=coords(base,binder);target_ca=coords(base,target);rows=[]
 jobs=[(pos,aa) for pos in [44,74,75,76] for aa in ['D','N','E','Q']]
 for pos,aa in jobs[shard::2]:
  sid=f'v20_p{pos}{aa}';state('optimizing',id=sid);p=base.clone()
  assert pos in case['remodel_positions']
  R.protocols.simple_moves.MutateResidue(p.pdb_info().pdb2pose('D',pos),{'D':'ASP','N':'ASN','E':'GLU','Q':'GLN'}[aa]).apply(p)
  accept='OD1' if aa in ['D','N'] else 'OE1'
  polar_constraint(p,atom(p,'A',134,'NE2'),atom(p,'D',pos,accept))
  polar_constraint(p,atom(p,'D',43,'NH2'),atom(p,'A',135,'OE1'))
  constrained=sf.clone();constrained.set_weight(R.core.scoring.atom_pair_constraint,1.0);constrained.set_weight(R.core.scoring.angle_constraint,1.0)
  distances=cdist(coords(p,binder),coords(p,target))
  ib=[binder[i] for i in range(80) if distances[i].min()<12]
  it=[target[i] for i in range(len(target)) if distances[:,i].min()<12]
  task=pyrosetta.standard_packer_task(p);task.or_include_current(True)
  for i in range(1,p.total_residue()+1):
   if i in ib+it:task.nonconst_residue_task(i).restrict_to_repacking()
   else:task.nonconst_residue_task(i).prevent_repacking()
  mm=R.core.kinematics.MoveMap();mm.set_bb(False);mm.set_chi(False);mm.set_jump(False)
  jump=p.num_jump();assert p.fold_tree().downstream_jump_residue(jump)==binder[0];mm.set_jump(jump,True)
  for i in ib+it:mm.set_chi(i,True)
  for repeat in range(2):
   R.protocols.minimization_packing.PackRotamersMover(constrained,task).apply(p)
   minim=R.protocols.minimization_packing.MinMover(mm,constrained,'lbfgs_armijo_nonmonotone',.001,True);minim.max_iter(300);minim.apply(p)
  p.dump_pdb(str(out/(sid+'_constrained.pdb')))
  p.remove_constraints()
  pack(p,False,binder,target)
  assert np.max(np.abs(coords(p,target)-target_ca))<1e-4
  assert np.max(np.abs(cdist(coords(p,binder),coords(p,binder))-cdist(original,original)))<.002
  seq=''.join(p.residue(i).name1() for i in binder)
  assert all(seq[i-1]==case['sequence'][i-1] for i in case['fixed_positions'])
  file=out/(sid+'.pdb');p.dump_pdb(str(file));m=metric(p);a=ProteinAnalysis(seq)
  displacement=float(np.sqrt(np.mean(np.sum((coords(p,binder)-original)**2,axis=1))))
  reasons=[]
  if m['matched_requested_sites']!=2:reasons.append('requested polar pair did not survive constraint removal')
  if m['strong_interface_hbond_count']<baseline['strong_interface_hbond_count']+1:reasons.append('strong Hbond count not improved')
  if m['delta_unsatisfied_Hbonds']>baseline['delta_unsatisfied_Hbonds']:reasons.append('more unsatisfied polar groups')
  if m['dG_REU']>min(0,baseline['dG_REU']-3):reasons.append('energy not improved/favorable')
  if m['shape_complementarity']<.45:reasons.append('poor shape')
  if m['minimum_glycosite_ND2_A']<8 or m['minimum_interchain_backbone_A']<1.8:reasons.append('glycosite/backbone geometry')
  if displacement>6:reasons.append('excessive pose displacement')
  glyco=any(seq[i]=='N' and seq[i+1]!='P' and seq[i+2] in 'ST' for i in range(78))
  if a.gravy()>.5 or 'C' in seq or glyco:reasons.append('sequence proxy')
  row={'id':sid,'backbone_id':sid,'parent_backbone':case['backbone_id'],'case_id':'qe_zero','context':'direct_polar_constraint_removed','geometry_condition':'stableQE','sequence':seq,'backbone':str(file),'fixed_positions':case['fixed_positions'],'remodel_positions':case['remodel_positions'],'mutation':{'position':pos,'from':case['sequence'][pos-1],'to':aa},'requested_polar_sites':case['requested_polar_sites'],'locked_polar_partner_positions':m['locked_polar_partner_positions'],'GRAVY':a.gravy(),'pI':a.isoelectric_point(),'Cys':seq.count('C'),'NXS_NXT':glyco,'polar_metrics':m,'parent_polar_metrics':baseline,'pose_displacement_A':displacement,'constraints_removed_before_scoring':True,'polar_gate_pass':not reasons,'polar_rejection_reasons':reasons}
  rows.append(row);(r/f'direct-polar-results-{shard}.json').write_text(json.dumps(rows,indent=2));print(sid,m['matched_requested_sites'],m['strong_interface_hbond_count'],round(m['dG_REU'],2),reasons,flush=True)
 state('complete',designs=len(rows))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

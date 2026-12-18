import os
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
import numpy as np
from Bio.SeqUtils import seq3
import pyrosetta
from pyrosetta import rosetta as R
pyrosetta.init('-mute all -ex1 -ex2aro -use_input_sc -constant_seed -jran 2020')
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
def hbonds(p,sites):
 sf(p);hs=R.core.scoring.hbonds.HBondSet();R.core.scoring.hbonds.fill_hbond_set(p,False,hs);unique={}
 def xyz(v):return np.array([v.x,v.y,v.z])
 for k in range(1,hs.nhbonds()+1):
  h=hs.hbond(k);di=h.don_res();ai=h.acc_res();dc=p.pdb_info().chain(di);ac=p.pdb_info().chain(ai)
  if (dc=='D')==(ac=='D'):continue
  hi=h.don_hatm();da=p.residue(di).atom_base(hi);aa=h.acc_atm()
  d=xyz(p.residue(di).xyz(da));hyd=xyz(p.residue(di).xyz(hi));a=xyz(p.residue(ai).xyz(aa))
  angle=float(np.rad2deg(np.arccos(np.clip(np.dot(d-hyd,a-hyd)/(np.linalg.norm(d-hyd)*np.linalg.norm(a-hyd)),-1,1))))
  distance=float(np.linalg.norm(d-a));energy=float(h.energy())
  if energy>=-.1 or distance>3.5 or angle<120:continue
  rec={'donor_chain':dc,'donor_residue':p.pdb_info().number(di),'donor_atom':p.residue(di).atom_name(da).strip(),'acceptor_chain':ac,'acceptor_residue':p.pdb_info().number(ai),'acceptor_atom':p.residue(ai).atom_name(aa).strip(),'energy_REU':energy,'donor_acceptor_distance_A':distance,'D_H_A_angle_degrees':angle}
  key=tuple(rec[k] for k in ['donor_chain','donor_residue','donor_atom','acceptor_chain','acceptor_residue','acceptor_atom'])
  if key not in unique or energy<unique[key]['energy_REU']:unique[key]=rec
 pairs=list(unique.values());matches=[];partners=set()
 for site in sites:
  matched=[]
  for h in pairs:
   role=site['role'];equivalent={site['atom']}
   if site['resname']=='GLU' and role=='acceptor':equivalent={'OE1','OE2'}
   if h[role+'_chain']==site['chain'] and h[role+'_residue']==site['residue'] and h[role+'_atom'] in equivalent:
    other='acceptor' if role=='donor' else 'donor'
    if h[other+'_chain']=='D':matched.append(h);partners.add(h[other+'_residue'])
  matches.append({'site':site,'matched':bool(matched),'bonds':matched})
 return {'strong_interface_hbonds':pairs,'strong_interface_hbond_count':len(pairs),'requested_site_matches':matches,'matched_requested_sites':sum(x['matched'] for x in matches),'new_donor_site_matched':matches[0]['matched'],'locked_polar_partner_positions':sorted(partners),'carboxylate_oxygen_equivalence_used':True}
def evaluate(path,sequence,sites,dest):
 p=pyrosetta.pose_from_pdb(str(path));binder=[i for i in range(1,p.total_residue()+1) if p.pdb_info().chain(i)=='D'];target=[i for i in range(1,p.total_residue()+1) if p.pdb_info().chain(i)!='D']
 assert len(binder)==80 and len(target)==492
 before=coords(p,binder+target)
 for i,aa in zip(binder,sequence):
  if p.residue(i).name1()!=aa:R.protocols.simple_moves.MutateResidue(i,seq3(aa).upper()).apply(p)
 pack(p,False,binder,target)
 assert np.max(np.abs(coords(p,binder+target)-before))<1e-4
 p.dump_pdb(str(dest));metrics=measure(p);metrics.update(hbonds(p,sites))
 bx=np.array([[p.residue(i).xyz(a).x,p.residue(i).xyz(a).y,p.residue(i).xyz(a).z] for i in binder for a in range(1,p.residue(i).nheavyatoms()+1)])
 gly=[p.residue(i).xyz('ND2') for i in target if p.pdb_info().number(i)+87 in [133,229] and p.residue(i).has('ND2')]
 metrics['minimum_glycosite_ND2_A']=min(float(np.linalg.norm(bx-np.array([v.x,v.y,v.z]),axis=1).min()) for v in gly)
 return metrics

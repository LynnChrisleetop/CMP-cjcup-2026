
from pathlib import Path
import json,sys,runpy,re,concurrent.futures,os
import numpy as np
from scipy.spatial.distance import cdist
from Bio.SeqUtils import seq3
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
tl=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/polar-direction-beta-v20-20261120')
sys.path.insert(0,str(tl))
from polar_utils import pyrosetta as pr,R,sf,pack,coords
old=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/IL7RA/design-1-1-recheck-20261121')
sp={'__file__':str(old/'probe_N182.py')}
exec(compile((old/'probe_N182.py').read_text().split('\nrows=[]',1)[0],'glycan-library','exec'),sp)
rad,atoms,radii,frame,lib=(sp[k] for k in ['rad','atoms','radii','frame','lib'])
pdb=r/'input.pdb';out=r/'local-models';out.mkdir(exist_ok=True)
items=json.loads((r/'proposals.json').read_text())
shard=int(sys.argv[1])
def eval_case(x):
 p=pr.pose_from_pdb(str(pdb))
 t=list(range(1,220));b=list(range(220,300))
 assert p.pdb_info().chain(t[-1])=='A' and p.pdb_info().chain(b[-1])=='D'
 bb0=coords(p,t+b)
 for i,a in zip(b,x['sequence']):
  if p.residue(i).name1()!=a:R.protocols.simple_moves.MutateResidue(i,seq3(a).upper()).apply(p)
 pack(p,False,b,t)
 assert np.max(np.abs(coords(p,t+b)-bb0))<.002
 iam=R.protocols.analysis.InterfaceAnalyzerMover()
 iam.set_interface(R.core.pose.DockingPartners.docking_partners_from_string('A_D'))
 iam.set_scorefunction(sf);iam.set_pack_separated(True);iam.set_pack_input(False)
 iam.set_compute_interface_sc(True);iam.set_compute_interface_delta_hbond_unsat(True);iam.apply(p)
 d=out/(x['id']+('_'+str(shard) if x['id']=='shared_face_03' else '')+'.pdb');p.dump_pdb(str(d))
 m=PDBParser(QUIET=True).get_structure('r',d)[0];t,b=list(m)
 site=list(t)[161]
 org,rot=frame(site);ta=atoms(z for z in t if z is not site);ba=atoms(b)
 gt=[]
 for _,aa,xyz in lib:
  for angle in [-30,-15,0,15,30]:
   a=np.deg2rad(angle);s,c=np.sin(a),np.cos(a)
   z=xyz@np.array([[1,0,0],[0,c,-s],[0,s,c]])@rot.T+org
   def measure(at):
    ds=cdist(z,[v.coord for v in at]);over=radii(aa)[:,None]+radii(at)[None,:]-ds
    return float(ds.min()),int((over>.6).sum())
   td,tc=measure(ta);bd,bc=measure(ba)
   if not tc:gt.append((bd,bc))
 return dict(x,backbone=str(d),local_dG_REU=float(iam.get_interface_dG()),dSASA_A2=float(iam.get_interface_delta_sasa()),SC=float(iam.get_all_data().sc_value),unsat=float(iam.get_interface_delta_hbond_unsat()),glyco_target_compatible=len(gt),glyco_no_binder_overlap=sum(not z[1] for z in gt),glyco_min_sep_A=min((z[0] for z in gt),default=None),glyco_direct_ND2_A=float(np.linalg.norm(np.array([v.coord for v in ba])-org,axis=1).min()))
rows=[]
# Obtain a same-process repacked parent on both shards.
base=eval_case(items[0]);rows.append(base)
for item in items[1+shard::2]:
 row=eval_case(item);rows.append(row)
 (r/f'local-{shard}.json').write_text(json.dumps(rows,indent=2))
 print(row['id'],row['local_dG_REU'],row['SC'],row['unsat'],row['glyco_target_compatible'],row['glyco_no_binder_overlap'],row['glyco_min_sep_A'],flush=True)
(r/f'local-{shard}.complete').write_text(str(len(rows)))


from pathlib import Path
import json,sys,runpy,re,concurrent.futures,os
import numpy as np
from scipy.spatial.distance import cdist
from Bio.SeqUtils import seq3
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
tl=r.parents[1]/'TL1A/polar-direction-beta-v20-20261120'
sys.path.insert(0,str(tl))
from polar_utils import pyrosetta as pr,R,sf,pack,coords
old=r.parent/'design-1-1-recheck-20261121'
sp={'__file__':str(old/'probe_N182.py')}
exec(compile((old/'probe_N182.py').read_text().split('\nrows=[]',1)[0],'glycan-library','exec'),sp)
rad,atoms,radii,frame,lib=(sp[k] for k in ['rad','atoms','radii','frame','lib'])
pdb=r/'input.pdb';out=r/'local-models';out.mkdir(exist_ok=True)
items=json.loads((r/'proposals.json').read_text())
shard=2
def eval_case(x):
 p=pr.pose_from_pdb(str(x.get('reference_override',pdb)))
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
 d=out/(x['id']+('_'+str(shard) if x['id']=='parent_1_1' else '')+'.pdb');p.dump_pdb(str(d))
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
source=PDBParser(QUIET=True).get_structure('x',pdb)[0];t,b=list(source)
tx=np.array([a.coord for z in t for a in z if a.element in rad]);bx=np.array([a.coord for z in b for a in z if a.element in rad])
dd=cdist(tx,bx)
bx_contact=bx[dd.min(axis=0)<5];tx_contact=tx[dd.min(axis=1)<5]
normal=bx_contact.mean(0)-tx_contact.mean(0);normal/=np.linalg.norm(normal)
n=list(t)[161]['ND2'].coord
away=bx_contact.mean(0)-n
tangent=away-normal*(away@normal);tangent/=np.linalg.norm(tangent)
rows=[]
best=next(x for x in items if x['id']=='interface_03')
for direction,delta in [('tangent08',0.8*tangent),('tangent16',1.6*tangent),('hybrid08',.8*tangent+.4*normal),('hybrid16',1.6*tangent+.4*normal)]:
 lines=[]
 for line in pdb.read_text().splitlines():
  if line.startswith('ATOM') and line[21]=='D':
   pos=np.array([float(line[k:k+8]) for k in [30,38,46]])+delta
   line=line[:30]+''.join(f'{v:8.3f}' for v in pos)+line[54:]
  lines.append(line)
 d=r/(direction+'.pdb');d.write_text('\n'.join(lines)+'\n')
 item=dict(best,id='shift_'+direction,reference_override=str(d),translation_A=delta.tolist())
 row=eval_case(item);rows.append(row);print(row['id'],row['local_dG_REU'],row['unsat'],row['glyco_min_sep_A'],row['glyco_no_binder_overlap'],flush=True)
 (r/'shift-summary.json').write_text(json.dumps(rows,indent=2))


import json,sys
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
sys.path.insert(0,str(r.parents[1]/'TL1A/polar-direction-beta-v20-20261120'))
from polar_utils import pyrosetta as pr,R,sf,pack,coords
old=r.parent/'interface-consensus-20261122/af2-complex/shared_face_03'
out=r/'af2-repaired';out.mkdir(exist_ok=True)
pa=PDBParser(QUIET=True)
def load(f):
 t,b=list(pa.get_structure('x',f)[0]);return t,b
def xyz(c):return np.array([a.coord for a in c.get_atoms() if a.element not in ('H','D')])
rows=[]
for f in sorted(old.glob('model_*.pdb')):
 pose=pr.pose_from_pdb(str(f))
 assert pose.total_residue()==299
 start=coords(pose,list(range(1,300)),('N','CA','C','O'))
 before_t,before_b=load(f);d0=cdist(xyz(before_t),xyz(before_b))
 target_chain,binder_chain=before_t.id,before_b.id
 center=219+28
 assert pose.residue(center).name3()=='TYR'
 clist=[]
 for i in range(220,300):
  if i==center:continue
  if np.linalg.norm(coords(pose,[i])[0]-coords(pose,[center])[0])<7:clist.append(i)
 best=None
 for selected in [[center],[center]+clist]:
  test=pose.clone()
  pack(test,False,selected,[])
  outp=out/f'{f.stem}-sidechain-{len(selected)}.pdb'
  test.dump_pdb(str(outp))
  ta,ba=load(outp)
  # Write patched coordinates onto the original AF2 atom records, preserving atom names/order and excluding newly added termini.
  updates={(z.id[1],u.name):u.coord for z in ba for u in z if u.element not in ('H','D')}
  orig_lines=[]
  for line in f.read_text().splitlines():
   if line.startswith('ATOM') and line[21]==binder_chain:
    key=(int(line[22:26]),line[12:16].strip())
    if key in updates:
     line=line[:30]+''.join(f'{x:8.3f}' for x in updates[key])+line[54:]
   orig_lines.append(line)
  outp.write_text('\n'.join(orig_lines)+'\n')
  ta,ba=load(outp);ds=cdist(xyz(ta),xyz(ba))
  assert np.max(np.abs(coords(test,list(range(1,300)),('N','CA','C','O'))-start))<.002
  assert np.array_equal(xyz(ta),xyz(before_t))
  result=dict(model=f.stem,raw_prediction_preserved=True,raw_min_A=float(d0.min()),repaired_min_A=float(ds.min()),
       raw_overlaps=int((d0<1.5).sum()),repaired_overlaps=int((ds<1.5).sum()),mutable_binder_positions=[i-219 for i in selected],
       Tyr28_OH_to_K158_O_A=float(np.linalg.norm(ba[28]['OH'].coord-ta[138]['O'].coord)),path=str(outp),target_fixed=True,all_backbone_fixed=True)
  rank=(result['repaired_overlaps'],len(selected),-result['repaired_min_A'])
  if best is None or rank<best[0]:best=(rank,result)
  if not result['repaired_overlaps']:break
 rows.append(best[1])
(r/'AF2-repair.json').write_text(json.dumps(rows,indent=2))
print(rows,flush=True)

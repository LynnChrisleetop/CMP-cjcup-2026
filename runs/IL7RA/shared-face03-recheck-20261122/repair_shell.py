
import json,sys
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
sys.path.insert(0,str(r.parents[1]/'TL1A/polar-direction-beta-v20-20261120'))
from polar_utils import pyrosetta as pr,R,sf,pack,coords
old=r.parent/'interface-consensus-20261122/af2-complex/shared_face_03'
out=r/'af2-interface-repacked';out.mkdir(exist_ok=True)
pa=PDBParser(QUIET=True)
def load(f):
 t,b=list(pa.get_structure('x',f)[0]);return t,b
def xyz(c):return np.array([a.coord for a in c.get_atoms() if a.element not in ('H','D')])
rad={'O':1.52,'N':1.55,'C':1.70,'S':1.80}
def heavy(c):return [a for z in c for a in z if a.element in rad]
def statistics(t,b):
 a,v=heavy(t),heavy(b)
 ds=cdist([x.coord for x in a],[x.coord for x in v])
 ov=np.array([rad[x.element] for x in a])[:,None]+np.array([rad[x.element] for x in v])[None,:]-ds
 top=np.unravel_index(ov.argmax(),ov.shape);i,j=top
 return dict(minimum_A=float(ds.min()),overlap_1_5=int((ds<1.5).sum()),vdw_severe=int((ov>.6).sum()),max_vdw_overlap_A=float(ov.max()),closest_vdw_pair=[a[i].parent.id[1]+20,a[i].name,v[j].parent.id[1],v[j].name])
rows=[]
for f in sorted(old.glob('model_*.pdb')):
 t,b=load(f);initial=statistics(t,b)
 a,v=heavy(t),heavy(b)
 ds=cdist([x.coord for x in a],[x.coord for x in v])
 z,w=np.where(ds<5)
 ts=sorted({a[i].parent.id[1] for i in z})
 bs=sorted({219+v[j].parent.id[1] for j in w})
 pose=pr.pose_from_pdb(str(f)); allres=list(range(1,300))
 start=coords(pose,allres,('N','CA','C','O'))
 tried=[]
 for scale in [2.,6.,15.]:
  score=sf.clone()
  score.set_weight(R.core.scoring.fa_rep,sf.get_weight(R.core.scoring.fa_rep)*scale)
  pack.__globals__['sf']=score
  q=pose.clone();pack(q,False,bs,ts)
  assert np.max(np.abs(coords(q,allres,('N','CA','C','O'))-start))<.002
  dst=out/f'{f.stem}-rep{int(scale)}.pdb'
  q.dump_pdb(str(dst));nt,nb=load(dst)
  # Preserve submitted-sequence atoms and original atom set, with only sidechain coordinates updated.
  changes={(c.id,z.id[1],a.name):a.coord for c in (nt,nb) for z in c for a in z if a.name not in ('N','CA','C','O','OXT')}
  lines=[]
  for line in f.read_text().splitlines():
   if line.startswith('ATOM'):
    k=(line[21],int(line[22:26]),line[12:16].strip());p=changes.get(k)
    if p is not None:line=line[:30]+''.join(f'{n:8.3f}' for n in p)+line[54:]
   lines.append(line)
  dst.write_text('\n'.join(lines)+'\n');nt,nb=load(dst)
  result=statistics(nt,nb)
  result.update(model=f.stem,repulsion_multiplier=scale,Tyr28_OH_to_K158_O_A=float(np.linalg.norm(nb[28]['OH'].coord-nt[138]['O'].coord)),path=str(dst),fixed_backbone=True,raw_metrics=initial)
  tried.append(result)
  if result['vdw_severe']==0:break
 best=min(tried,key=lambda x:(x['overlap_1_5'],x['vdw_severe'],x['max_vdw_overlap_A'],x['repulsion_multiplier']))
 rows.append(best);print(best,flush=True)
(out/'summary.json').write_text(json.dumps(rows,indent=2))

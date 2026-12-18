from portfolio_geometry import load,xyz,save,r
from scipy.spatial.distance import cdist
import numpy as np
m=load(r.parent/'coordinates/cross_76_1.pdb')
b=m['D'];a=m['A']
origin=b[76]['CA'].coord
exit=b[1]['CA'].coord
delta=exit-origin
axis=delta/np.linalg.norm(delta)
probe_axis=np.eye(3)[np.argmin(abs(axis))]
u=np.cross(axis,probe_axis);u/=np.linalg.norm(u)
v=np.cross(axis,u)
obstacles=np.vstack([xyz(b[i]) for i in range(3,75)])
receptor=xyz(a)
rows={}
for link in (2,3):
 steps=link+1
 length=3.8
 span=np.sqrt(length**2-(np.linalg.norm(delta)/steps)**2)
 outcomes=[]
 for sign in (-1,1):
  for k in range(0,360,5):
   phase=np.radians(k)+sign*np.arange(steps)*2*np.pi/steps
   offsets=delta/steps+span*(np.cos(phase)[:,None]*u+np.sin(phase)[:,None]*v)
   block=origin+np.cumsum(offsets,axis=0)
   assert np.linalg.norm(block[-1]-exit)<1e-4
   points=block[:-1]
   tr=float(cdist(points,receptor).min())
   br=float(cdist(points,obstacles).min())
   outcomes.append((min(tr,br),tr,br,k,sign))
 best=max(outcomes)
 rows[link]=dict(trial_count=len(outcomes),coarse_CA_path_best_min_A=best[0],nearest_target_A=best[1],
     nearest_nonlocal_binder_A=best[2],control_note='Coarse equal-step CA-space clearance proxy, not peptide torsion or a closed all-atom structure.')
save(r/'clearance-probe.json',rows)
print(rows)

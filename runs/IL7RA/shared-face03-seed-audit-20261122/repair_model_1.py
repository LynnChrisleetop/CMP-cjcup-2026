import json,math
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist

r=Path(__file__).resolve().parent
src=r.parent/'shared-face03-recheck-20261122/af2-interface-repacked/model_1-final.pdb'
parser=PDBParser(QUIET=True)
t,b=list(parser.get_structure('source',src)[0])
site=t[138]
assert site.resname=='LYS'
radius=dict(C=1.70,N=1.55,O=1.52,S=1.80)
def heavy(chain):
    return [a for a in chain.get_atoms() if a.element in radius]
def xyz(atoms):
    return np.array([a.coord for a in atoms],dtype=float)
def radii(atoms):
    return np.array([radius[a.element] for a in atoms])
def rotate(points,start,end,deg):
    axis=end-start
    axis/=np.linalg.norm(axis)
    v=points-end
    rad=math.radians(deg)
    return end+v*math.cos(rad)+np.cross(axis,v)*math.sin(rad)+np.outer(v@axis,axis)*(1-math.cos(rad))
mobile=[site[k] for k in ['CD','CE','NZ']]
cb,cg=xyz([site['CB'],site['CG']])
binder=heavy(b)
env=[a for a in heavy(t) if a.parent is not site and np.linalg.norm(a.coord-cg)<14]
same=[site[k] for k in ['N','CA','C','O','CB','CG']]
others=env+binder+same
mask=np.ones((3,len(others)),dtype=bool)
mask[:,-6:]=np.array([[1,0,1,1,0,0],[1,1,1,1,0,0],[1,1,1,1,1,0]],dtype=bool)
base=xyz(mobile)
def overlap(x):
    return radii(mobile)[:,None]+radii(others)[None,:]-cdist(x,xyz(others))
prior=overlap(base)
start=len(env);end=start+len(binder)
best=None
for chi2 in range(-180,181,5):
    swung=rotate(base,cb,cg,chi2)
    for chi3 in range(-180,181,5):
        cand=swung.copy()
        cand[1:]=rotate(swung[1:],cg,swung[0],chi3)
        cand=np.round(cand,3)
        ov=overlap(cand)
        severe=(ov>.6)&mask
        new=int((severe&(prior<=.6)).sum()-((severe&(prior<=.6))[:,start:end]).sum())
        if new: continue
        score=(int(severe[:,start:end].sum()), abs(chi2)+abs(chi3),float(ov[:,start:end].max()))
        if best is None or score<best[0]:
            best=score,chi2,chi3,cand
assert best is not None
score,chi2,chi3,cand=best
updates=dict(zip([a.name for a in mobile],cand))
out=r/'AF2-model_1-Lys158-repair.pdb'
lines=[]
for line in src.read_text().splitlines():
    atom=line[12:16].strip()
    if line.startswith('ATOM') and line[21]==t.id and int(line[22:26])==138 and atom in updates:
        line=line[:30]+''.join(f'{x:8.3f}' for x in updates[atom])+line[54:]
    lines.append(line)
out.write_text('\n'.join(lines)+'\n')
t2,b2=list(parser.get_structure('repaired',out)[0])
assert np.array_equal(xyz(heavy(b)),xyz(heavy(b2)))
assert all(np.array_equal(a.coord,z.coord) for a,z in zip(heavy(t),heavy(t2)) if not (a.parent is site and a.name in updates))
def metric(ta,ba):
    d=cdist(xyz(ta),xyz(ba))
    ov=radii(ta)[:,None]+radii(ba)[None,:]-d
    return dict(vdw_severe=int((ov>.6).sum()),hard=int((d<1.5).sum()),minimum_A=float(d.min()),Lys158_CD_Tyr28_OH_A=float(np.linalg.norm(ta[0].parent.parent[138]['CD'].coord-ba[0].parent.parent[28]['OH'].coord)))
exported=xyz([t2[138][a.name] for a in mobile])
exported_overlap=overlap(exported)
new_overlaps=((exported_overlap>.6)&(prior<=.6)&mask)
new_overlaps[:,start:end]=False
assert not new_overlaps.any()
result=dict(before=metric(heavy(t),heavy(b)),after=metric(heavy(t2),heavy(b2)),chi2_deg=chi2,chi3_deg=chi3,output=out.name,new_intrachain_severe=0)
(r/'AF2-model_1-repair.json').write_text(json.dumps(result,indent=2))
print(result)

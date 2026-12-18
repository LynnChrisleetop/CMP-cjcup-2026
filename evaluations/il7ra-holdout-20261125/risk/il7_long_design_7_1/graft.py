
import json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/IL7RA/design-1-1-recheck-20261121/probe_N182.py')
scope={'__file__':str(p)}
exec(compile(p.read_text().split('\nrows=[]',1)[0],'3DI3-linked-glycan-library','exec'),scope)
lib,coords,radii,atoms=(scope[k] for k in ['lib','coords','radii','atoms'])
old=r.parent/'interface-consensus-20261122'
out=r/'OF3-N182';out.mkdir(exist_ok=True)
parser=PDBParser(QUIET=True)
def rotate(points,o,a,degrees):
 a=a/np.linalg.norm(a);v=points-o;theta=np.deg2rad(degrees);s,c=np.sin(theta),np.cos(theta)
 return o+v*c+np.cross(a,v)*s+np.outer(v@a,a)*(1-c)
def frame(cg,o,n):
 a=cg-n;a/=np.linalg.norm(a);b=o-n;b-=a*(a@b);b/=np.linalg.norm(b)
 return np.stack([a,b,np.cross(a,b)],axis=1)
rows=[]
for seed in [46, 47, 48, 49]:
 f=Path({46: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-expansion-followup-20261122/IL7RA/fold/il7_long_design_7_1/seed46/il7_long_design_7_1/model.pdb', 47: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-expansion-followup-20261122/IL7RA/fold/il7_long_design_7_1/seed47/il7_long_design_7_1/model.pdb', 48: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-ipsae-priority-20261122/IL7RA/il7_long_design_7_1/seed48/il7_long_design_7_1/model.pdb', 49: '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/competition-ipsae-priority-20261122/IL7RA/il7_long_design_7_1/seed49/il7_long_design_7_1/model.pdb'}[seed])
 m=parser.get_structure(str(seed),f)[0];t,b=list(m)
 assert len(t)==219 and len(b) in (91,93)
 site=list(t)[161];assert site.resname=='ASN'
 target=atoms(z for z in t if z is not site);binder=atoms(b)
 tx,bx=map(coords,[target,binder]);tr,br=map(radii,[target,binder])
 fixed={k:site[k].coord.astype(float) for k in ['CA','CB','CG','OD1','ND2']}
 def candidate(chi1,chi2):
  cg,o,n=rotate(np.array([fixed[k] for k in ['CG','OD1','ND2']]),fixed['CB'],fixed['CB']-fixed['CA'],chi1)
  o,n=rotate(np.array([o,n]),cg,cg-fixed['CB'],chi2)
  x=np.array([cg,o,n]); rr=np.array([1.70,1.52,1.55])
  if (chi1 or chi2) and np.any(rr[:,None]+tr[None,:]-cdist(x,tx)>.60):return []
  if np.any(rr[:,None]+br[None,:]-cdist(x,bx)>.60):return []
  a=frame(cg,o,n);ret=[]
  for origin,aa,local in lib:
   ar=radii(aa);first=aa[0].parent
   first_c1=next(j for j,y in enumerate(aa) if y.parent==first and y.name=='C1')
   root=local[first_c1]
   for tw in [-30,-15,0,15,30]:
    base=rotate(local,np.zeros(3),np.array([1.,0.,0.]),tw)
    c1=base[first_c1]
    for ntw in [-30,0,30]:
     g=rotate(base,c1,c1,ntw)@a.T+n
     ds=cdist(g,tx)
     to=int((ar[:,None]+tr[None,:]-ds>.60).sum())
     # For the distal GlcNAc also test the attachment residue itself.
     mask=[i for i,y in enumerate(aa) if y.parent!=first]
     sa=atoms([site]);sv=np.array([dict(CG=cg,OD1=o,ND2=n).get(y.name,y.coord) for y in sa])
     to+=int((ar[mask,None]+radii(sa)[None,:]-cdist(g[mask],sv)>.60).sum())
     db=cdist(g,bx);bo=int((ar[:,None]+br[None,:]-db>.60).sum())
     ret.append((dict(seed=seed,donor_3DI3_site=origin,chi1_shift=chi1,chi2_shift=chi2,attachment_axis_twist=tw,link_twist=ntw,
                       target_overlap=to,binder_overlap=bo,binder_min_A=float(db.min()),
                       C1_ND2_A=float(np.linalg.norm(g[first_c1]-n))),aa,g,x))
  return ret
 candidates=candidate(0,0)
 fixed_ok=sum(y[0]['target_overlap']==0 for y in candidates)
 if not fixed_ok:
  for i in [0,-30,30,-120,120]:
   for j in [-120,-90,-60,-30,0,30,60,90,120,180]:
    if i or j:candidates.extend(candidate(i,j))
 cases=[z for z in candidates if z[0]['target_overlap']==0]
 assert candidates
 best=min(candidates,key=lambda z:(z[0]['target_overlap'],z[0]['binder_overlap'],abs(z[0]['chi1_shift'])+abs(z[0]['chi2_shift']),-z[0]['binder_min_A']))
 rec,aa,g,x=best
 rec.update(tested=len(candidates),fixed_site_target_compatible=fixed_ok,target_compatible=len(cases),target_and_binder_compatible=sum(z[0]['binder_overlap']==0 for z in cases))
 if not rec['target_overlap'] and not rec['binder_overlap']:
  lines=[];aids={};nidx=None
  for l in f.read_text().splitlines():
   if l.startswith(('ATOM','TER')):
    if l.startswith('ATOM') and l[21]==t.id and int(l[22:26])==site.id[1]:
     key=l[12:16].strip()
     if key in ['CG','OD1','ND2']:l=l[:30]+''.join(f'{u:8.3f}' for u in x[['CG','OD1','ND2'].index(key)])+l[54:]
     if key=='ND2': nidx=int(l[6:11])
    lines.append(l)
  last=max(int(l[6:11]) for l in lines if l.startswith(('ATOM','TER')) and l[6:11].strip());first=aa[0].parent
  links=[]
  for y,v in zip(aa,g):
   last+=1;idx=1 if y.parent==first else 2
   lines.append(f'HETATM{last:5d} {(" "+y.name):4s} NAG G{idx:4d}    {v[0]:8.3f}{v[1]:8.3f}{v[2]:8.3f}  1.00  0.00           {y.element}')
   aids[(idx,y.name)]=last
  assert nidx and 1.2<rec['C1_ND2_A']<1.65
  links=[f"CONECT{nidx:5d}{aids[1,'C1']:5d}",f"CONECT{aids[1,'O4']:5d}{aids[2,'C1']:5d}"]
  dest=out/f'seed{seed}-N182.pdb'
  dest.write_text('\n'.join(lines+links+['END'])+'\n')
  t2,b2,g2=list(parser.get_structure('g',dest)[0])
  assert np.array_equal(coords(atoms(b2)),coords(atoms(b)))
  rec['path']=str(dest)
 rows.append(rec)
 print(seed,rec,flush=True)
(out/'summary.json').write_text(json.dumps(rows,indent=2))

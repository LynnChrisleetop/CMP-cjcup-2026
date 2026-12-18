
import json,math
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
o=r/'af2-interface-repacked'
rad={'O':1.52,'N':1.55,'C':1.70,'S':1.80}
pa=PDBParser(QUIET=True)
def atoms(c):return [a for z in c for a in z if a.element in rad]
def xyz(a):return np.array([z.coord for z in a],float)
def rr(a):return np.array([rad[z.element] for z in a])
def rotate(x,o,a,d):
 a=a/np.linalg.norm(a);v=x-o;q=math.radians(d)
 return o+v*math.cos(q)+np.cross(a,v)*math.sin(q)+np.outer(v@a,a)*(1-math.cos(q))
rows=[]
for z in json.loads((o/'summary.json').read_text()):
 f=Path(z['path']);t,b=list(pa.get_structure('x',f)[0]);site=b[28]
 ta=atoms(t);ba=atoms(q for q in b if q is not site)
 mobile=[x for x in site if x.element in rad and x.name not in ('N','CA','C','O','CB')]
 src=xyz(mobile);key={x.name:i for i,x in enumerate(mobile)};n1=len(ta)
 env=ta+ba
 keep=np.linalg.norm(xyz(env)-site['CB'].coord,axis=1)<12
 e=xyz(env)[keep];rad_e=rr(env)[keep];is_target=np.arange(len(env))[keep]<n1
 base=rr(mobile)[:,None]+rad_e[None,:]-cdist(src,e)
 # Skip no contacts as pre-existing exemptions for the target. Reject new serious intrabinder overlaps.
 best=None
 ca,cb=[site[k].coord.astype(float) for k in ['CA','CB']]
 for q in range(-180,181,5):
  one=rotate(src,cb,cb-ca,q);cg=one[key['CG']]
  idx=[i for i,x in enumerate(mobile) if x.name!='CG']
  for w in range(-180,181,5):
   cand=one.copy();cand[idx]=rotate(cand[idx],cg,cg-cb,w)
   ov=rr(mobile)[:,None]+rad_e[None,:]-cdist(cand,e)
   inner=int(((ov[:,~is_target]>.6)&(base[:,~is_target]<=.6)).sum())
   # The rest of the Tyr residue is held fixed. Check bonds beyond the natural CB/CG local neighborhood.
   distal=[i for i,x in enumerate(mobile) if x.name in ['CE1','CE2','CZ','OH']]
   bb=[site[k] for k in ['N','CA','C','O']]
   selfov=rr(mobile)[distal,None]+rr(bb)[None,:]-cdist(cand[distal],xyz(bb))
   selfcount=int((selfov>.6).sum())
   changed=int((ov[:,is_target]>.6).sum())
   rank=(inner+selfcount,changed,abs(q)+abs(w),float(ov[:,is_target].max()))
   if best is None or rank<best[0]:best=(rank,q,w,cand)
 rank,q,w,cand=best
 updates={x.name:v for x,v in zip(mobile,cand)}
 out=o/f"{z['model']}-final.pdb";ls=[]
 for line in f.read_text().splitlines():
  if line.startswith('ATOM') and line[21]==b.id and int(line[22:26])==28 and line[12:16].strip() in updates:
   line=line[:30]+''.join(f'{n:8.3f}' for n in updates[line[12:16].strip()])+line[54:]
  ls.append(line)
 out.write_text('\n'.join(ls)+'\n')
 t2,b2=list(pa.get_structure('y',out)[0]);ta,ba=atoms(t2),atoms(b2);ds=cdist(xyz(ta),xyz(ba))
 ov=rr(ta)[:,None]+rr(ba)[None,:]-ds
 assert np.array_equal(xyz(atoms(t)),xyz(ta))
 assert all(np.array_equal(x[k].coord,y[k].coord) for x,y in zip(b,b2) for k in ['N','CA','C','O'])
 result=dict(z,final_path=str(out),extra_tyr28_chi_shift_deg=[q,w],final_min_A=float(ds.min()),final_severe=int((ov>.6).sum()),final_lt1_5=int((ds<1.5).sum()),final_Tyr28_OH_to_K158_O_A=float(np.linalg.norm(t2[138]['O'].coord-b2[28]['OH'].coord)),new_intrabinder_severe_pairs=rank[0])
 rows.append(result);print(result,flush=True)
(o/'final-summary.json').write_text(json.dumps(rows,indent=2))

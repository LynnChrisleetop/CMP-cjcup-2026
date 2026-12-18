from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent;data=json.loads((r/'independent-prediction-review.json').read_text());parser=PDBParser(QUIET=True);cache={}
def fit(x,y):
 u,_,v=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v;shift=y.mean(0)-x.mean(0)@rot
 return rot,shift,float(np.sqrt(np.mean(np.sum((x@rot+shift-y)**2,axis=1))))
def rmsd(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
def extract(e):
 key=e['folder']
 if key in cache:return cache[key]
 m=parser.get_structure('s',str(Path(key)/'model.pdb'))[0];ch=max(e['contacts_by_chain_atom_pairs'],key=e['contacts_by_chain_atom_pairs'].get);rr=list(m[ch]);br=list(m[e['binder']])
 bx=np.array([a.coord for rr0 in br for a in rr0 if a.element!='H']);ep=set()
 for i,res in enumerate(rr):
  tx=np.array([a.coord for a in res if a.element!='H'])
  if i>=16 and np.linalg.norm(bx[:,None]-tx[None,:],axis=-1).min()<5:ep.add(i)
 result=(np.array([x['CA'].coord for x in rr]),np.array([x['CA'].bfactor for x in rr]),np.array([x['CA'].coord for x in br]),ep,ch)
 cache[key]=result;return result
local=[];anchor=[]
for sid in sorted({x['id'] for x in data['records']}):
 af=[x for x in data['records'] if x['id']==sid and x['engine']=='AF2'];of=[x for x in data['records'] if x['id']==sid and x['engine']=='OF3']
 for a,b in itertools.product(af,of):
  x,xpl,xb,xe,ac=extract(a);y,ypl,yb,ye,bc=extract(b)
  rot,shift,tr=fit(x[16:],y[16:])
  anchor.append({'id':sid,'AF2':a['replicate'],'OF3':b['replicate'],'anchor_AF2':ac,'anchor_OF3':bc,'target_core_RMSD_A':tr,'binder_RMSD_after_anchor_fit_A':rmsd(xb@rot+shift,yb)})
  idx=sorted(i for i in xe&ye if xpl[i]>=70 and ypl[i]>=70);rec={'id':sid,'AF2':a['replicate'],'OF3':b['replicate'],'shared_highconfidence_epitope_CA':len(idx)}
  if len(idx)>=8:
   rot,shift,tr=fit(x[idx],y[idx]);rec.update(positions_full180=[i+1 for i in idx],epitope_fit_RMSD_A=tr,binder_RMSD_after_shared_epitope_fit_A=rmsd(xb@rot+shift,yb))
  else:rec['status']='insufficient_common_epitope_for_local_fit'
  local.append(rec)
(r/'anchor-aligned-pose-review.json').write_text(json.dumps(anchor,indent=2))
(r/'local-epitope-pose-review.json').write_text(json.dumps({'method':'Dominant contact monomer; shared heavy-atom<5 A epitope CA with pLDDT>=70 in both predictions; >=8 CA required. Supplement, not replacement, for full-trimer and core alignment.','records':local},indent=2))
parent='alt80_design_3_0';variants=['alt80_mpnn_3_0_t0_s1','alt80_consensus_01','alt80_consensus_02','alt80_consensus_03','alt80_contact_01'];paired=[]
for e in data['records']:
 if e['id'] not in variants:continue
 candidates=[x for x in data['records'] if x['id']==parent and x['engine']==e['engine'] and x['replicate']==e['replicate']]
 if not candidates:continue
 p=candidates[0];xb=extract(e)[2];yb=extract(p)[2];assert len(xb)==len(yb)==80
 rot,shift,body=fit(xb[:53],yb[:53]);aligned=xb@rot+shift
 paired.append({'id':e['id'],'parent':parent,'engine':e['engine'],'replicate':e['replicate'],'first53_CA_fit_RMSD_A':body,'last_turn_54_58_RMSD_A':rmsd(aligned[53:58],yb[53:58]),'turn_and_helix_start_54_62_RMSD_A':rmsd(aligned[53:62],yb[53:62]),'last_helix_59_79_RMSD_A':rmsd(aligned[58:79],yb[58:79]),'paired_ipSAE10_delta':e['binder_pair_ipSAE_10']-p['binder_pair_ipSAE_10'],'paired_pLDDT_delta':e['binder_pLDDT']-p['binder_pLDDT']})
(r/'alt3-paired-structure-review.json').write_text(json.dumps({'method':'Match exact AF2 model or OF3 seed to native parent. Align binder CA1–53, evaluate actual generated final turn54–58 plus helix start54–62 and helix59–79. This family has different turn positions from legacy V12; no legacy52–58 shortcut.','records':paired},indent=2))
print('local fits',len(local),'paired variant comparisons',len(paired))


from pathlib import Path
import json,itertools
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;plan=json.loads((r/'plan.json').read_text());seqs=plan['sequences']
source=json.loads((r/'ipsae/source-index.json').read_text())
scores=json.loads((r/'ipsae/binder-pair-scores.json').read_text())
designs={x['id']:Path(x['backbone']) for x in plan['new_candidates']}
old=json.loads((r.parent/'diversity-v13-20261118/ipsae/source-index.json').read_text())
for sid in seqs:
 if sid not in designs:
  ref=next(x for x in old if x['id']==sid and x['engine']=='OF3' and x['replicate']=='seed42')
  designs[sid]=Path(ref['folder'])/'model.pdb'
parser=PDBParser(QUIET=True)
def data(path):
 st=parser.get_structure('x',str(path))[0]
 chains={c.id:[res for res in c if res.id[0]==' '] for c in st}
 ca={c:np.array([res['CA'].coord for res in rr]) for c,rr in chains.items()}
 seq={c:''.join(seq1(res.resname) for res in rr) for c,rr in chains.items()}
 binder=next(c for c,s in seq.items() if len(s)==80)
 targets=[c for c,s in seq.items() if len(s) in [164,180]]
 assert len(targets)==3
 xyz=np.array([a.coord for res in chains[binder] for a in res if a.element not in ['H','D']])
 ep=set();minimum=1e9;clashes=0;contacts={};glyco=[]
 for c in targets:
  count=0;offset=71 if len(chains[c])==180 else 87
  for j,res in enumerate(chains[c],1):
   heavy=np.array([a.coord for a in res if a.element not in ['H','D']]);dist=cdist(xyz,heavy)
   minimum=min(minimum,float(dist.min()));clashes+=int((dist<1.5).sum());count+=int((dist<5).sum())
   if (dist<5).any():ep.add(j+offset)
   if j+offset in [133,229] and 'ND2' in res:
    assert res.resname=='ASN'
    glyco.append(float(np.linalg.norm(xyz-res['ND2'].coord,axis=1).min()))
  contacts[c]=count
 return {'chains':chains,'ca':ca,'seq':seq,'binder':binder,'targets':targets,'epitope':ep,'minimum':minimum,'clashes':clashes,'contacts':contacts,'glyco':min(glyco) if glyco else None}
def fit(x,y):
 xm=x.mean(0);ym=y.mean(0);u,s,vt=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);rot=u@d@vt
 return rot,ym-xm@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
rows=[]
for entry in source:
 sid=entry['id'];x=data(Path(entry['folder'])/'model.pdb');ref=data(designs[sid])
 assert x['seq'][x['binder']]==seqs[sid]
 target=(r.parent/'af2-interface-beta-v18-20261119/target.fasta').read_text().splitlines()[1]
 assert all(x['seq'][c]==target for c in x['targets'])
 bx=x['ca'][x['binder']];by=ref['ca'][ref['binder']]
 rot,t=fit(bx,by);fold=rms(bx@rot+t,by)
 xx=np.concatenate([x['ca'][c][16:] for c in x['targets']])
 variants=[];stable_variants=[]
 for perm in itertools.permutations(ref['targets']):
  yy=np.concatenate([ref['ca'][c][16:] if len(ref['ca'][c])==180 else ref['ca'][c] for c in perm])
  rot,t=fit(xx,yy);variants.append((rms(xx@rot+t,yy),rms(bx@rot+t,by)))
  residual=np.linalg.norm(xx@rot+t-yy,axis=1);keep=np.argsort(residual)[:int(len(xx)*.8)]
  sr,st=fit(xx[keep],yy[keep]);stable_variants.append((rms(xx[keep]@sr+st,yy[keep]),rms(bx@sr+st,by)))
 targetrms=min(a for a,b in variants);pose=min(b for a,b in variants if a<=targetrms+0.25)
 stable_target=min(a for a,b in stable_variants);stable_pose=min(b for a,b in stable_variants if a<=stable_target+.25)
 pair=[z for z in scores if z['folder']==entry['folder'] and z['direction_type']=='max']
 ep=x['epitope'];rp=ref['epitope']
 pl=[res['CA'].bfactor for res in x['chains'][x['binder']]]
 rec={'id':sid,'engine':entry['engine'],'replicate':entry['replicate'],'source':entry['source'],'binder_pLDDT':float(np.mean(pl)),'ipSAE10':max(z['ipSAE'] for z in pair if z['cutoff']==10),'ipSAE15':max(z['ipSAE'] for z in pair if z['cutoff']==15),'binder_fold_CA_RMSD_to_design_or_control_A':fold,'binder_pose_CA_RMSD_to_design_or_control_A':pose,'target_core_CA_RMSD_to_design_or_control_A':targetrms,'target_80pct_core_CA_RMSD_A':stable_target,'binder_pose_CA_RMSD_stable_core_A':stable_pose,'epitope_UniProt_5A':sorted(ep),'design_epitope_Jaccard':len(ep&rp)/len(ep|rp) if ep|rp else 0,'new_patch_contacts':sorted(ep&set(plan['new_epitope_positions'])),'minimum_heavy_atom_distance_A':x['minimum'],'heavy_atom_pairs_below_1_5A':x['clashes'],'minimum_predicted_glycosite_ND2_distance_A':x['glyco'],'reference':str(designs[sid]),'sequence_and_mapping_valid':True}
 rows.append(rec)
(r/'structural-review.json').write_text(json.dumps(rows,indent=2))
summary=[]
for sid in seqs:
 rec={'id':sid}
 for engine in ['AF2','OF3']:
  rr=[x for x in rows if x['id']==sid and x['engine']==engine]
  rec[engine]={'n':len(rr)}
  if rr:
   for field in ['ipSAE10','binder_pLDDT','binder_fold_CA_RMSD_to_design_or_control_A','binder_pose_CA_RMSD_to_design_or_control_A','design_epitope_Jaccard','binder_pose_CA_RMSD_stable_core_A']:
    values=[x[field] for x in rr];rec[engine][field]={'mean':float(np.mean(values)),'min':min(values),'max':max(values)}
 summary.append(rec)
(r/'summary.json').write_text(json.dumps(summary,indent=2))
print('reviewed',len(rows),'structures')

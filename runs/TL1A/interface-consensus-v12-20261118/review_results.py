from pathlib import Path
import json,statistics
import numpy as np
from Bio.PDB import PDBParser
r=Path(__file__).resolve().parent
index=json.loads((r/'ipsae/source-index.json').read_text())
scores=json.loads((r/'ipsae/binder-pair-scores.json').read_text())
parser=PDBParser(QUIET=True)
def load(entry):
 d=Path(entry['folder']);m=parser.get_structure('x',d/'model.pdb')[0]
 xyz=[np.array([res['CA'].coord for res in ch if 'CA' in res],dtype=float) for ch in m]
 data=json.loads((d/'confidence.json').read_text());return xyz,np.array(data['pae']),np.array(data['plddt'])
def fit(x,y):
 xm=x.mean(0);ym=y.mean(0);u,_,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v
 return rot,ym-xm@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=-1))))
parents={x['id']:x['parent'] for x in json.loads((r/'selection.json').read_text())}
rows=[]
for entry in index:
 parent_id=parents.get(entry['id'],'d20_v11_07')
 matching=[x for x in index if x['id']==parent_id and x['engine']==entry['engine'] and x['replicate']==entry['replicate']]
 if not matching:continue
 base=matching[0];xyz,pae,pl=load(entry);ref,refpae,refpl=load(base)
 assert [len(x) for x in xyz]==[180,180,180,80]
 b=xyz[-1];rb=ref[-1]
 nonloop=np.r_[np.arange(51),np.arange(58,80)];rot,tr=fit(b[nonloop],rb[nonloop])
 loop=rms(b[51:58]@rot+tr,rb[51:58]);fold=rms(b@rot+tr,rb)
 def contacts(ca):
  dist=np.linalg.norm(np.concatenate(ca[:3])[:,None]-ca[-1][None,:],axis=-1)
  return set(np.where(dist<8)[0]),dist
 cset,dist=contacts(xyz);refset,rdist=contacts(ref)
 # Use most-contacted target monomer and confidently predicted shared core for pose.
 ci=int(np.argmax([np.count_nonzero(dist[i*180:(i+1)*180]<8) for i in range(3)]))
 ri=int(np.argmax([np.count_nonzero(rdist[i*180:(i+1)*180]<8) for i in range(3)]))
 mask=(pl[ci*180:(ci+1)*180]>=70)&(refpl[ri*180:(ri+1)*180]>=70);mask[:16]=False
 assert mask.sum()>80
 rot,tr=fit(xyz[ci][mask],ref[ri][mask])
 pose=rms(b@rot+tr,rb)
 epitope=set(i%180 for i in cset);repitope=set(i%180 for i in refset)
 contactpairs=np.where(dist<8);ti,bi=contactpairs;bi=bi+540
 pairpae=float(np.mean(np.r_[pae[ti,bi],pae[bi,ti]])) if len(ti) else None
 record={'id':entry['id'],'reference_parent':parent_id,'engine':entry['engine'],'replicate':entry['replicate'],'binder_pLDDT':float(pl[540:].mean()),'loop2_pLDDT':float(pl[591:598].mean()),'loop2_RMSD_to_matched_parent_A':loop,'binder_fold_RMSD_A':fold,'binder_pose_RMSD_after_confident_target_fit_A':pose,'target_fit_CA_count':int(mask.sum()),'epitope_position_Jaccard':len(epitope&repitope)/len(epitope|repitope),'contact_PAE_mean_A':pairpae,'CA_contact_pairs_under8A':len(ti)}
 
 rt,rbidx=np.where(rdist[ri*180:(ri+1)*180]<8)
 nt=ci*180+rt;bt=540+rbidx;ot=ri*180+rt
 record['fixed_parent_interface_PAE_mean_A']=float(np.mean(np.r_[pae[nt,bt],pae[bt,nt]]))
 record['parent_fixed_interface_PAE_mean_A']=float(np.mean(np.r_[refpae[ot,bt],refpae[bt,ot]]))
 record['fixed_interface_PAE_delta_A']=record['fixed_parent_interface_PAE_mean_A']-record['parent_fixed_interface_PAE_mean_A']
 record['parent_interface_CA_contact_retention']=float(np.mean(dist[nt,rbidx]<8))
 for cut in [10,15]:
  vals=[x['ipSAE'] for x in scores if x['id']==entry['id'] and x['engine']==entry['engine'] and x['replicate']==entry['replicate'] and x['cutoff']==cut and x['direction_type']=='max']
  record['ipSAE'+str(cut)]=max(vals)
 rows.append(record)
(r/'structure-and-interface-review.json').write_text(json.dumps(rows,indent=2))
summary=[]
for sid in dict.fromkeys(x['id'] for x in rows):
 out={'id':sid}
 for engine in ['AF2','OF3']:
  rr=[x for x in rows if x['id']==sid and x['engine']==engine]
  if not rr:continue
  record={'n':len(rr),'ipSAE10_mean':statistics.mean(x['ipSAE10'] for x in rr),'ipSAE15_mean':statistics.mean(x['ipSAE15'] for x in rr),'binder_pLDDT_mean':statistics.mean(x['binder_pLDDT'] for x in rr),'loop2_RMSD_max_A':max(x['loop2_RMSD_to_matched_parent_A'] for x in rr),'pose_RMSD_max_A':max(x['binder_pose_RMSD_after_confident_target_fit_A'] for x in rr),'contact_PAE_mean_A':statistics.mean(x['contact_PAE_mean_A'] for x in rr),'fixed_interface_PAE_delta_mean_A':statistics.mean(x['fixed_interface_PAE_delta_A'] for x in rr),'parent_contact_retention_min':min(x['parent_interface_CA_contact_retention'] for x in rr),'epitope_Jaccard_min':min(x['epitope_position_Jaccard'] for x in rr)}
  deltas=[];pldeltas=[];priority_deltas=[]
  for x in rr:
   base=next(y for y in rows if y['id']==x['reference_parent'] and y['engine']==engine and y['replicate']==x['replicate'])
   deltas.append(x['ipSAE10']-base['ipSAE10']);pldeltas.append(x['binder_pLDDT']-base['binder_pLDDT'])
   priority=next(y for y in rows if y['id']=='d20_v11_07' and y['engine']==engine and y['replicate']==x['replicate'])
   priority_deltas.append(x['ipSAE10']-priority['ipSAE10'])
  record.update(reference_parent=rr[0]['reference_parent'],paired_ipSAE10_delta_to_priority_mean=statistics.mean(priority_deltas),paired_ipSAE10_deltas=deltas,paired_ipSAE10_delta_mean=statistics.mean(deltas),paired_pLDDT_delta_mean=statistics.mean(pldeltas))
  out[engine]=record
 summary.append(out)
(r/'screen-summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))

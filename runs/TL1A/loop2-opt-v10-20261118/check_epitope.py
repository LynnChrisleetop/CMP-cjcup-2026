from pathlib import Path
import json,itertools
import numpy as np
from scipy.spatial import cKDTree
r=Path(__file__).resolve().parent;root=r.parent
ns={'__file__':str(r/'review_loop_structures.py')};exec((r/'review_loop_structures.py').read_text().split('items=json.loads')[0],ns)
cif,ca,fit=ns['cif'],ns['ca'],ns['fit']
def samples(folder,sid):
 m=json.loads((root/folder/(sid+'.manifest.json')).read_text())
 return [(s['seed'],cif(Path(m['output_dir'])/s['structure'])) for s in m['samples']]
def footprint(at):
 keys=[k for k in at if k[0]!='D'];xyz=np.array([at[k] for k in keys]);binder=[k for k in at if k[0]=='D'];near=cKDTree(xyz).query_ball_point(np.array([at[k] for k in binder]),4.5)
 target_indices={keys[i][1] for hits in near for i in hits};loop_contacts=sum(len(hits) for k,hits in zip(binder,near) if 52<=k[1]<=58)
 return target_indices,loop_contacts
out=[]
for sid,parent,parentfolder in [('d20_v10_02','d20_v8_03','of3-design2_0-interface-v8-20261118'),('d20_v10_04','d20_v9_02','of3-design2_0-stability-v9-20261118'),('d20_v10_05','d20_v9_02','of3-design2_0-stability-v9-20261118')]:
 ref=samples(parentfolder,parent)[0][1];base,_=footprint(ref)
 folders=['of3-design2_0-loop2-v10-20261118','of3-design2_0-loop2-v10-confirm-20261118'] if sid!='d20_v10_05' else ['of3-design2_0-loop2-v10-followup-20261118','of3-design2_0-loop2-v10-followup-confirm-20261118']
 for folder in folders:
  for seed,at in samples(folder,sid):
   current,loop_contacts=footprint(at);opts=[]
   for perm in itertools.permutations('ABC'):
    rot,t,tr=fit(np.concatenate([ca(at,c) for c in 'ABC']),np.concatenate([ca(ref,c) for c in perm]))
    br=float(np.sqrt(np.mean(np.sum((ca(at,'D')[:51]@rot+t-ca(ref,'D')[:51])**2,axis=1))))
    opts.append({'target_RMSD_A':tr,'binder_interface_half_pose_RMSD_A':br,'permutation':perm})
   best=min(opts,key=lambda x:x['target_RMSD_A'])
   out.append({'id':sid,'seed':seed,'parent':parent,'contact_target_residue_indices_union_over_homomer':sorted(current),'target_contact_index_Jaccard':len(current&base)/len(current|base),'loop_heavy_atom_contacts_under4_5A':loop_contacts,'best_target_alignment':best,'minimum_interface_pose_RMSD_over_symmetries_A':min(x['binder_interface_half_pose_RMSD_A'] for x in opts)})
(r/'epitope-retention.json').write_text(json.dumps(out,indent=2))
for sid in ['d20_v10_02','d20_v10_04','d20_v10_05']:
 rows=[x for x in out if x['id']==sid];print(sid,'siteJaccard',[round(x['target_contact_index_Jaccard'],2) for x in rows],'pose',[round(x['minimum_interface_pose_RMSD_over_symmetries_A'],2) for x in rows],'loop_contacts',[x['loop_heavy_atom_contacts_under4_5A'] for x in rows])

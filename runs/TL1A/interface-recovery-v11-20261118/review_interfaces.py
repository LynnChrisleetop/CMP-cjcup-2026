from pathlib import Path
import json,itertools
import numpy as np
from scipy.spatial import cKDTree
r=Path(__file__).resolve().parent;root=r.parent
ns={'__file__':str(root/'loop2-opt-v10-20261118/review_loop_structures.py')};exec(Path(ns['__file__']).read_text().split('items=json.loads')[0],ns)
cif,ca,fit=ns['cif'],ns['ca'],ns['fit']
def readmodels(folder,sid):
 f=root/folder/(sid+'.manifest.json')
 if not f.exists():return []
 m=json.loads(f.read_text());p=Path(m['output_dir'])
 return [(sample['seed'],cif(p/sample['structure']),json.loads((p/sample['confidence']).read_text()),json.loads((p/sample['mapping']).read_text())) for sample in m['samples']]
parents={}
for folder in ['of3-design2_0-loop2-v10-followup-20261118','of3-design2_0-loop2-v10-followup-confirm-20261118','of3-design2_0-interface-v11-holdout-20261118','of3-design2_0-interface-v11-Q-confirm-20261118']:
 for seed,at,conf,mp in readmodels(folder,'d20_v10_05'):parents[seed]=(at,conf,mp)
def contacts(at,conf,mp):
 ta=[(k,v) for k,v in at.items() if k[0]!='D'];bb=[(k,v) for k,v in at.items() if k[0]=='D']
 hits=cKDTree(np.array([v for k,v in ta])).query_ball_point(np.array([v for k,v in bb]),4.5)
 pairs=set()
 for (bk,_),nn in zip(bb,hits):
  for j in nn:
   tk=ta[j][0];pairs.add((tk[0],tk[1],bk[1]))
 # token residue_index is global zero-based within this protein assembly; verify via atom metadata
 token={}
 atoms={x['atom_index']:x for x in mp['atoms']}
 for t in mp['tokens']:
  aa=atoms[t['atom_indices'][0]];token[(t['chain_id'],aa['residue_number'])]=t['token_index']
 pae=np.array(conf['pae']);a=[pae[token[(ch,i)],token[('D',j)]] for ch,i,j in pairs];b=[pae[token[('D',j)],token[(ch,i)]] for ch,i,j in pairs]
 return {'pairs':pairs,'target_residues':{i for ch,i,j in pairs},'binder_residues':{j for ch,i,j in pairs},'pair_count':len(pairs),'contact_PAE_target_to_binder_A':float(np.mean(a)) if a else None,'contact_PAE_binder_to_target_A':float(np.mean(b)) if b else None,'loop_contact_pairs':sum(52<=j<=58 for ch,i,j in pairs)}
rows=[]
for item in json.loads((r/'selection.json').read_text()):
 sid=item['id'];folder='of3-design2_0-interface-v11-single-20261118' if sid in ['d20_v11_04','d20_v11_05'] else 'of3-design2_0-interface-v11-20261118'
 if sid in ['d20_v11_06','d20_v11_07']:folder='of3-design2_0-interface-v11-position57-20261118'
 models=readmodels(folder,sid)
 if sid=='d20_v11_05':models+=readmodels('of3-design2_0-interface-v11-holdout-20261118',sid)
 if sid=='d20_v11_06':models+=readmodels('of3-design2_0-interface-v11-Q-confirm-20261118',sid)
 if sid=='d20_v11_07':models+=readmodels('of3-design2_0-interface-v11-R-confirm-20261118',sid)
 for seed,at,conf,mp in models:
  ref,rc,rm=parents[seed];c=contacts(at,conf,mp);pc=contacts(ref,rc,rm)
  opts=[]
  for perm in itertools.permutations('ABC'):
   rot,t,tr=fit(np.concatenate([ca(at,ch) for ch in 'ABC']),np.concatenate([ca(ref,ch) for ch in perm]))
   delta=ca(at,'D')[:51]@rot+t-ca(ref,'D')[:51]
   opts.append({'target_RMSD_A':tr,'interface_1_51_RMSD_A':float(np.sqrt(np.mean(np.sum(delta**2,axis=1)))),'target_chain_permutation':perm})
  best=min(opts,key=lambda x:x['interface_1_51_RMSD_A'])
  rows.append({'id':sid,'seed':seed,'parent':'d20_v10_05','symmetry_alignment_min_interface_RMSD':best,'best_target_alignment':min(opts,key=lambda x:x['target_RMSD_A']),'target_residue_Jaccard_union_over_homomer':len(c['target_residues']&pc['target_residues'])/len(c['target_residues']|pc['target_residues']),'binder_contact_residues':sorted(c['binder_residues']),'contact_pair_count':c['pair_count'],'loop_contact_pairs':c['loop_contact_pairs'],**{k:c[k] for k in ['contact_PAE_target_to_binder_A','contact_PAE_binder_to_target_A']},'parent_contact_PAE_target_to_binder_A':pc['contact_PAE_target_to_binder_A'],'parent_contact_PAE_binder_to_target_A':pc['contact_PAE_binder_to_target_A']})
(r/'interface-retention.json').write_text(json.dumps(rows,indent=2))
for row in rows:print(row['id'],row['seed'],'pose',round(row['symmetry_alignment_min_interface_RMSD']['interface_1_51_RMSD_A'],3),'Jaccard',round(row['target_residue_Jaccard_union_over_homomer'],3),'contact_PAE',round(row['contact_PAE_target_to_binder_A'],3),round(row['contact_PAE_binder_to_target_A'],3))

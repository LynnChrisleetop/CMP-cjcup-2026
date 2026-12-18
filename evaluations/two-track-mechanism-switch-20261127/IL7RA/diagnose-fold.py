from portfolio_geometry import r,read,save,load,ca,xyz,glycan
import numpy as np
from scipy.spatial.distance import cdist
raw=load(r/'coordinates/cross_76_1.pdb')
shape=ca(raw['D'])
pairs=[]
for name,row in read(r/'monomer/results.json').items():
    m=load(row['prediction_path'])['A']
    mca=ca(m)
    rot,mod=glycan.fit(mca,shape)
    dev=np.linalg.norm(mca@rot+mod-shape,axis=1)
    foot={j:sorted(i for i,res in enumerate(raw['D'],1) if cdist(xyz(res),xyz(raw['A'][j-20])).min()<5)
          for j in (75,77,79,158,159,161)}
    metrics=[]
    for i in range(8,len(shape)-8):
        sl=np.r_[0:i]
        el=np.r_[i:len(shape)]
        rt,xt=glycan.fit(mca[sl],shape[sl])
        ref_error=np.linalg.norm(mca@rt+xt-shape,axis=1)
        metrics.append(dict(cut_after=i,alignment_rmsd_N=float(np.sqrt(np.mean(ref_error[sl]**2))),
                            post_alignment_rmsd_C=float(np.sqrt(np.mean(ref_error[el]**2)))))
    dp=cdist(shape,shape)
    dm=cdist(mca,mca)
    set_a={tuple(v) for v in np.argwhere((dp<8)&(abs(np.arange(len(shape))[:,None]-np.arange(len(shape))[None,:])>=5))}
    set_b={tuple(v) for v in np.argwhere((dm<8)&(abs(np.arange(len(shape))[:,None]-np.arange(len(shape))[None,:])>=5))}
    top=np.argsort(dev)[::-1][:12]
    row=dict(candidate_id=name,residue_deviation_A=dev.tolist(),top_residues=[int(i)+1 for i in top],
             binder_anchors=foot,anchor_dev_A={f:float(np.mean(dev[np.array(ids)-1])) for f,ids in foot.items() if ids},
             fold_contact_Jaccard=len(set_a&set_b)/max(1,len(set_a|set_b)),fold_contacts_lost=len(set_a-set_b)//2,
             fold_contacts_gained=len(set_b-set_a)//2,N_core_alignment_series=metrics)
    pairs.append((row,mca))
r0,t0=glycan.fit(pairs[0][1],pairs[1][1])
same=float(np.sqrt(np.mean(np.sum((pairs[0][1]@r0+t0-pairs[1][1])**2,axis=1))))
data=dict(candidates=[q for q,_ in pairs],between_two_monomer_predictions_RMSD_A=same)
save(r/'fold-diagnosis.json',data)
print('pair RMDS',same)
for row,_ in pairs:
 print(row['candidate_id'],row['top_residues'],row['anchor_dev_A'],row['fold_contact_Jaccard'],row['fold_contacts_lost'],row['fold_contacts_gained'])
 print('N60',row['N_core_alignment_series'][60-8])

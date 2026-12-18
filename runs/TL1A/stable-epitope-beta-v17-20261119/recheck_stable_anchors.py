from pathlib import Path
import json,itertools,numpy as np
from Bio.PDB import PDBParser,ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
refst=parser.get_structure('t',r/'inputs/target_core_ABC.pdb');ref=refst[0]
ShrakeRupley(n_points=200).compute(refst,level='R')
refca=np.array([x['CA'].coord for x in ref['A']]);source=json.loads((r.parent/'independent-beta-v16-20261119/ipsae/source-index.json').read_text())
chosen=[x for x in source if x['id']=='d20_v12_02']
pl=[];errors=[]
for x in chosen:
 st=parser.get_structure('p',Path(x['folder'])/'model.pdb')[0]
 for ch in st:
  if len(ch)!=180:continue
  ca=np.array([res['CA'].coord for res in ch])[16:];p=np.array([res['CA'].bfactor for res in ch])[16:]
  def fit(ids):
   xx=ca[ids];yy=refca[ids];xm=xx.mean(0);ym=yy.mean(0);u,s,v=np.linalg.svd((xx-xm).T@(yy-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v;return rot,ym-xm@rot
  rot,t=fit(np.arange(164));err=np.linalg.norm(ca@rot+t-refca,axis=1);ids=np.argsort(err)[:131]
  rot,t=fit(ids);err=np.linalg.norm(ca@rot+t-refca,axis=1)
  pl.append(p);errors.append(err)
pl=np.array(pl);errors=np.array(errors)
oldrows=json.loads((r.parent/'independent-beta-v16-20261119/structural-review.json').read_text())
old_ep=set().union(*(set(x['epitope_UniProt_5A']) for x in oldrows if x['id'] in ['d20_v12_02','d20_v12_07']))
oldcoords=np.array([res['CA'].coord for c in ref for i,res in enumerate(c,88) if i in old_ep])
glyco=np.array([res['ND2'].coord for c in ref for i,res in enumerate(c,88) if i in [133,229] and 'ND2' in res])
rows=[]
for i,res in enumerate(ref['A']):
 uid=i+88;coord=res['CB'].coord if 'CB' in res else res['CA'].coord
 row={'UniProt':uid,'PDB_input_residue':i+17,'aa':seq1(res.resname),'SASA_A2':float(res.sasa),'mean_target_pLDDT':float(pl[:,i].mean()),'min_target_pLDDT':float(pl[:,i].min()),'mean_CA_displacement_A':float(errors[:,i].mean()),'max_CA_displacement_A':float(errors[:,i].max()),'distance_to_old_epitope_CA_A':float(np.linalg.norm(oldcoords-coord,axis=1).min()),'distance_to_glycosite_ND2_A':float(np.linalg.norm(glyco-coord,axis=1).min()),'old_epitope_residue':uid in old_ep}
 row['anchor_eligible']=row['min_target_pLDDT']>=80 and row['max_CA_displacement_A']<=2.5 and row['SASA_A2']>=25 and not row['old_epitope_residue'] and row['distance_to_old_epitope_CA_A']>=8 and row['distance_to_glycosite_ND2_A']>=10
 rows.append(row)
candidates=[x for x in rows if x['anchor_eligible']];clusters=[]
for a,c in itertools.combinations(candidates,2):
 pa=refca[a['UniProt']-88];pc=refca[c['UniProt']-88];distance=float(np.linalg.norm(pa-pc))
 if 3<=distance<=10:
  clusters.append({'anchors_UniProt':[a['UniProt'],c['UniProt']],'anchors_PDB':[a['PDB_input_residue'],c['PDB_input_residue']],'residues':a['aa']+c['aa'],'anchor_distance_A':distance,'minimum_target_pLDDT':min(a['min_target_pLDDT'],c['min_target_pLDDT']),'maximum_target_CA_displacement_A':max(a['max_CA_displacement_A'],c['max_CA_displacement_A']),'SASA_sum_A2':a['SASA_A2']+c['SASA_A2'],'distance_to_original_patch_centroid_A':float(np.linalg.norm((pa+pc)/2-refca[np.arange(92,100)-17].mean(0)))})
clusters.sort(key=lambda x:(x['maximum_target_CA_displacement_A'], -x['SASA_sum_A2']))
(r/'stable-target-surface-holdout-v16.json').write_text(json.dumps({'prediction_chains':len(pl),'old_epitope':sorted(old_ep),'residues':rows,'eligible_clusters':clusters},indent=2))
print('eligible residues',[(x['UniProt'],x['aa'],round(x['SASA_A2']),round(x['min_target_pLDDT'],1)) for x in candidates])
print('clusters',json.dumps(clusters[:20],indent=2))

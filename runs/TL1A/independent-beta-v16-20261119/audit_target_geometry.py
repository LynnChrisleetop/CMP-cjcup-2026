from pathlib import Path
import json,itertools,numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
ref=parser.get_structure('t',r/'inputs/target_core_ABC.pdb')[0]
seq=(r.parent/'af2-independent-beta-v16-20261119/target.fasta').read_text().splitlines()[1]
assert all(''.join(seq1(x.resname) for x in c)==seq[16:] for c in ref)
def fit(x,y):
 xm=x.mean(0);ym=y.mean(0);u,s,v=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);rot=u@d@v
 return rot,ym-xm@rot
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=-1))))
rows=[]
sources=json.loads((r/'ipsae/source-index.json').read_text())
# Include historical OF3 control native pose as a reference for target-alone conformation comparison.
sources+= [x for x in json.loads((r.parent/'beta-validation-v15-20261119/ipsae/source-index.json').read_text()) if x['id']=='d20_v12_02' and x['engine']=='OF3' and x['replicate']=='seed42']
for x in sources:
 st=parser.get_structure('p',Path(x['folder'])/'model.pdb')[0];targets=[c for c in st if len(c)==180]
 result=[]
 for c in targets:
  ca=np.array([res['CA'].coord for res in c])[16:]
  refca=np.array([res['CA'].coord for res in ref['A']])
  rot,t=fit(ca,refca);err=np.linalg.norm(ca@rot+t-refca,axis=1)
  # Full-target positions92..99 / UniProt163..170 map to core indices75..82.
  patch_idx=np.arange(92,100)-17
  core_idx=np.argsort(err)[:int(len(err)*.8)]
  rr,tt=fit(ca[core_idx],refca[core_idx])
  patch_cas=ca[patch_idx]@rr+tt
  patch_ref=refca[patch_idx]
  plddt=np.array([res['CA'].bfactor for res in c])[16:]
  result.append({'chain':c.id,'all_core_RMSD_A':rms(ca@rot+t,refca),'best80percent_core_RMSD_A':rms(ca[core_idx]@rr+tt,refca[core_idx]),'new_patch_CA_RMSD_after_corefit_A':rms(patch_cas,patch_ref),'new_patch_mean_pLDDT':float(plddt[patch_idx].mean()),'largest_deviation_UniProt':[int(i)+88 for i in np.argsort(err)[-10:]],'new_patch_residue_CA_displacement_A':{str(int(i)+88):float(np.linalg.norm(ca[i]@rr+tt-refca[i])) for i in patch_idx}})
 rows.append({'id':x['id'],'engine':x['engine'],'replicate':x['replicate'],'chains':result})
(r/'target-geometry-audit.json').write_text(json.dumps({'sequence_mapping_exact':True,'reference':str(r/'inputs/target_core_ABC.pdb'),'rows':rows},indent=2))
for row in rows:print(row['id'],row['engine'],row['replicate'],[(round(x['all_core_RMSD_A'],2),round(x['best80percent_core_RMSD_A'],2),round(x['new_patch_CA_RMSD_after_corefit_A'],2)) for x in row['chains']])

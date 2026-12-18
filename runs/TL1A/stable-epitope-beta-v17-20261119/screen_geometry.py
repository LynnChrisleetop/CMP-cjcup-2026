from pathlib import Path
import json,gzip,itertools,numpy as np,pydssp
from Bio.PDB import PDBParser,MMCIFParser,PDBIO,Select
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;parser=PDBParser(QUIET=True)
ref=parser.get_structure('t',r/'inputs/target_core_ABC.pdb')[0]
refseq=''.join(seq1(x.resname) for x in ref['A'])
refca=[np.array([x['CA'].coord for x in ref[c]]) for c in 'ABC']
oldpath=r.parent/'tool-expansion-v14-20261118/rfd3-solmpnn/rfd3-inputs_tl1a_altpatch80_0_model_0/input.pdb'
old=parser.get_structure('old',oldpath)[0];oldca=np.array([x['CA'].coord for x in old['D']])
previous=json.loads((r.parent/'beta-validation-v15-20261119/structural-review.json').read_text())
old_epitope=set(next(x for x in previous if x['id']=='d20_v12_02' and x['engine']=='OF3' and x['replicate']=='seed42')['epitope_UniProt_5A'])
def fit(x,y):
 xc=x-x.mean(0);yc=y-y.mean(0);u,s,v=np.linalg.svd(xc.T@yc);d=np.eye(3);d[-1,-1]=np.linalg.det(u@v);return float(np.sqrt(np.mean(np.sum((xc@u@d@v-yc)**2,axis=1))))
rows=[];coordinates={}
for index,p in enumerate(sorted(r.glob('rfd3-seed*/*.cif.gz')),1):
 with gzip.open(p,'rt') as f:st=MMCIFParser(QUIET=True).get_structure('x',f)
 m=st[0];chains=list(m);targets=[c for c in chains if len(c)==164];binders=[c for c in chains if len(c)==80]
 sid=f'v17_bb{index:02d}';dest=r/'backbones'/sid;dest.mkdir(parents=True,exist_ok=True)
 assert len(targets)==3 and len(binders)==1
 assert all(''.join(seq1(x.resname) for x in c)==refseq for c in targets)
 b=binders[0];sequence=''.join(seq1(x.resname) for x in b)
 xyz=np.array([[x[a].coord for a in ['N','CA','C','O']] for x in b]);ca=xyz[:,1]
 ss=''.join(pydssp.assign(xyz,out_type='c3').tolist())
 tc=np.concatenate([np.array([x['CA'].coord for x in c]) for c in targets])
 trms=min(fit(tc,np.concatenate(v)) for v in itertools.permutations(refca))
 backbone=np.array([x.coord for c in targets for x in c.get_atoms() if x.name in ['N','CA','C','O']])
 mind=float(cdist(xyz.reshape(-1,3),backbone).min());steps=np.linalg.norm(ca[1:]-ca[:-1],axis=1)
 bh=np.array([a.coord for a in b.get_atoms() if a.element not in ['H','D']]);ep=set();contact_binder=set();contacts=0
 for c in targets:
  for j,res in enumerate(c,1):
   d=cdist(bh,np.array([a.coord for a in res if a.element not in ['H','D']]))
   contacts+=int((d<5).sum())
   if (d<5).any():ep.add(j+87)
 th=np.array([a.coord for c in targets for a in c.get_atoms() if a.element not in ['H','D']])
 for j,res in enumerate(b,1):
  if cdist(np.array([a.coord for a in res if a.element not in ['H','D']]),th).min()<5:contact_binder.add(j)
 condition=next(k for k in ['stableQE','stableDI','stableKN'] if k in p.name)
 anchors={'stableQE':{221,222},'stableDI':{232,233},'stableKN':{129,130}}[condition]
 patch=ep&anchors
 glyco=np.array([res['ND2'].coord for c in targets for j,res in enumerate(c,88) if j in [133,229] and 'ND2' in res])
 loop=np.array([res['CA'].coord for c in targets for j,res in enumerate(c,88) if j in range(163,171)])
 glycodist=float(cdist(bh,glyco).min());loopdist=float(cdist(bh,loop).min())
 overlap=len(ep&old_epitope)/len(ep) if ep else 1
 passes=trms<.5 and mind>=1.8 and steps.min()>3.4 and steps.max()<4.2 and ss.count('E')>=24 and ss.count('E')>ss.count('H') and len(ep)>=5 and len(patch)>=2 and overlap<=.25 and glycodist>=8 and loopdist>=8
 oldrms=fit(ca,oldca)
 row={'id':sid,'source':str(p),'condition':next(k for k in ['stableQE','stableDI','stableKN'] if k in p.name),'sequence_native':sequence,'beta_residues':ss.count('E'),'helix_residues':ss.count('H'),'secondary_structure':ss,'target_CA_RMSD_A':trms,'minimum_interchain_backbone_distance_A':mind,'CA_step_range_A':[float(steps.min()),float(steps.max())],'target_contact_positions_UniProt_5A':sorted(ep),'new_patch_contact_positions':sorted(patch),'binder_contact_positions_5A':sorted(contact_binder),'contact_atom_pairs_5A':contacts,'fraction_epitope_overlap_old_main':overlap,'fold_RMSD_to_V14_beta_A':oldrms,'minimum_glycosite_ND2_distance_A':glycodist,'minimum_unstable_loop_CA_distance_A':loopdist,'geometry_pass':bool(passes),'independent_from_V14_fold':oldrms>=2.5,'input_pdb':str(dest/'input.pdb')}
 for c in chains:m.detach_child(c.id)
 for i,c in enumerate(targets+[b]):
  c.id='ABCD'[i]
  for j,res in enumerate(list(c),1):c.detach_child(res.id);res.id=(' ',j,' ');c.add(res)
  m.add(c)
 io=PDBIO();io.set_structure(st);io.save(str(dest/'input.pdb'))
 class Binder(Select):
  def accept_chain(self,c):return c.id=='D'
 io.save(str(dest/'binder.pdb'),Binder())
 (dest/'geometry.json').write_text(json.dumps(row,indent=2));rows.append(row);coordinates[sid]=ca
good=[x for x in rows if x['geometry_pass'] and x['independent_from_V14_fold']]
good.sort(key=lambda x:(len(x['new_patch_contact_positions']),len(x['binder_contact_positions_5A']),x['beta_residues']),reverse=True)
chosen=[]
for condition in ['stableQE','stableDI','stableKN']:
 for x in [x for x in good if x['condition']==condition]:
  if sum(y['condition']==condition for y in chosen)>=1:break
  if all(fit(coordinates[x['id']],coordinates[y['id']])>=2.5 for y in chosen):chosen.append(x)
for x in good:
 if len(chosen)>=3:break
 if x not in chosen and all(fit(coordinates[x['id']],coordinates[y['id']])>=2.5 for y in chosen):chosen.append(x)
pairs=[{'id1':x['id'],'id2':y['id'],'fold_CA_RMSD_A':fit(coordinates[x['id']],coordinates[y['id']])} for x,y in itertools.combinations(rows,2)]
(r/'geometry-summary.json').write_text(json.dumps(rows,indent=2));(r/'backbone-pairwise-diversity.json').write_text(json.dumps(pairs,indent=2));(r/'selected-backbones.json').write_text(json.dumps(chosen,indent=2))
print('generated',len(rows),'geometry_pass',sum(x['geometry_pass'] for x in rows),'selected',len(chosen),flush=True)
for x in rows:print(x['id'],x['condition'],'beta',x['beta_residues'],'pass',x['geometry_pass'],'oldRMSD',round(x['fold_RMSD_to_V14_beta_A'],2),flush=True)

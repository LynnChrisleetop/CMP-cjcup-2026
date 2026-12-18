from pathlib import Path
import json,itertools,collections
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
r=Path(__file__).resolve().parent
parser=PDBParser(QUIET=True)
seqs=json.loads((r.parent/'af2-diversity-v13-20261118/sequences.json').read_text())
seqs.update(json.loads((r/'controls.json').read_text()))
target=(r.parent/'af2-diversity-v13-20261118/target.fasta').read_text().splitlines()[1]
locked=json.loads((r/'locked-shortlist.json').read_text())
old={x+16 for x in [13,14,15,16,24,25,27,33,35,36,37,38,69,71,72,73,74,100,101,103,104,105,106,120,122,150,151,152,153,154,156]}
generated={x['id']:x for x in json.loads((r/'generated-review.json').read_text()) if x['stage']=='intermediate_designs_inverse_folded'}
extra=r/'mpnn-validation-selection.json'
if extra.exists():
 for item in json.loads(extra.read_text())['items']:
  generated[item['id']]={'complex_pdb':item['reference_complex_pdb'],'binder_sequence':item['sequence'],'reference_scope':item['reference_scope']}
extra_consensus=r/'alt3-interface-consensus/selection.json'
if extra_consensus.exists():
 for item in json.loads(extra_consensus.read_text()):
  generated[item['id']]={'complex_pdb':item['reference_complex_pdb'],'binder_sequence':item['sequence'],'reference_scope':item['reference_scope']}
extra_contact=r/'alt3-contact-probe/selection.json'
if extra_contact.exists():
 for item in json.loads(extra_contact.read_text()):
  generated[item['id']]={'complex_pdb':item['reference_complex_pdb'],'binder_sequence':item['sequence'],'reference_scope':item['reference_scope']}
def fit(x,y):
 xc=x-x.mean(0);yc=y-y.mean(0);u,_,vt=np.linalg.svd(xc.T@yc);d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);rot=u@d@vt;shift=y.mean(0)-x.mean(0)@rot
 return rot,shift,float(np.sqrt(np.mean(np.sum((x@rot+shift-y)**2,axis=1))))
def chains(pdb,bc,full=True):
 model=parser.get_structure('s',str(pdb))[0]
 residues={c.id:[x for x in c if 'CA' in x and x.id[0]==' '] for c in model}
 tc=[c for c in residues if c!=bc];assert len(tc)==3
 ca={c:np.array([x['CA'].coord for x in rr]) for c,rr in residues.items()}
 return residues,tc,ca
def sym_pose(ca1,tc1,bc1,ca2,tc2,bc2,skip1=16,skip2=16):
 candidates=[]
 for perm in itertools.permutations(tc2):
  a=np.concatenate([ca1[c][skip1:] for c in tc1]);b=np.concatenate([ca2[c][skip2:] for c in perm])
  rot,shift,tr=fit(a,b);br=float(np.sqrt(np.mean(np.sum((ca1[bc1]@rot+shift-ca2[bc2])**2,axis=1))))
  candidates.append((tr,br))
 best=min(x[0] for x in candidates)
 return {'target_trimer_fit_A':best,'binder_pose_RMSD_A':min(x[1] for x in candidates if x[0]<=best+.5),'method':'minimum binder RMSD among trimer symmetry fits within 0.5 A of best target RMSD'}
scores=json.loads((r/'ipsae/binder-pair-scores.json').read_text())
source=json.loads((r/'ipsae/source-index.json').read_text())
records=[];structures={}
for e in source:
 sid=e['id']
 if e.get('reused_frozen_control') and sid not in [locked['priority'],locked['backup']]:continue
 folder=Path(e['folder']);bc=e['binder'];res,tc,ca=chains(folder/'model.pdb',bc)
 assert all(''.join(seq1(x.resname) for x in res[c])==target for c in tc)
 assert ''.join(seq1(x.resname) for x in res[bc])==seqs[sid]
 assert all(len(res[c])==180 for c in tc) and len(res[bc])==len(seqs[sid])
 conf=json.loads((folder/'confidence.json').read_text());pl=np.asarray(conf['plddt'])
 assert len(pl)==540+len(seqs[sid])
 ba=[a for x in res[bc] for a in x if a.element!='H']
 bx=np.array([a.coord for a in ba]);ep=set();contactcounts={};clashes=0;mind=1e6;glyco=[]
 for c in tc:
  ta=[(i,a) for i,x in enumerate(res[c],1) for a in x if a.element!='H'];tx=np.array([a.coord for i,a in ta])
  dist=np.linalg.norm(bx[:,None]-tx[None,:],axis=-1)
  hit=np.flatnonzero((dist<5).any(axis=0));ep.update(ta[j][0] for j in hit);contactcounts[c]=int((dist<5).sum())
  clashes+=int((dist<1.5).sum());mind=min(mind,float(dist.min()))
  for pos in [62,158]:
   rr=res[c][pos-1]
   if 'ND2' in rr:glyco.append(float(np.linalg.norm(bx-rr['ND2'].coord,axis=1).min()))
 rec={**e,'binder_length':len(seqs[sid]),'binder_pLDDT':float(pl[540:].mean()),'epitope_full180_positions':sorted(ep),'old_epitope_position_Jaccard':len(ep&old)/len(ep|old),'contacts_by_chain_atom_pairs':contactcounts,'interchain_heavy_pairs_under1_5A':clashes,'minimum_interface_heavy_distance_A':mind,'minimum_to_predicted_glycosite_ND2_A':min(glyco) if glyco else None,'new_patch_contact_positions':sorted(ep&{96,97}),'qualification':'not_assessed'}
 for cutoff in [10,15]:
  vals=[x['ipSAE'] for x in scores if x['folder']==e['folder'] and x['cutoff']==cutoff and x['direction_type']=='max']
  assert len(vals)==3,(sid,e['replicate'],len(vals))
  rec['binder_pair_ipSAE_'+str(cutoff)]=max(vals)
 if sid in generated:
  g=generated[sid];gres,gtc,gca=chains(g['complex_pdb'],'D',False)
  rec['vs_generated_pose']=sym_pose(ca,tc,bc,gca,gtc,'D',16,0)
  _,_,br=fit(ca[bc],gca['D']);rec['binder_fold_CA_RMSD_to_generated_A']=br
 structures[(sid,e['engine'],e['replicate'])]=(res,tc,ca,bc)
 records.append(rec)
comparisons=[]
for sid in sorted({x['id'] for x in records}):
 af=[x for x in records if x['id']==sid and x['engine']=='AF2'];of=[x for x in records if x['id']==sid and x['engine']=='OF3']
 for a,b in itertools.product(af,of):
  ar,at,ac,ab=structures[(sid,'AF2',a['replicate'])];br,bt,bc,bb=structures[(sid,'OF3',b['replicate'])]
  ae=set(a['epitope_full180_positions']);be=set(b['epitope_full180_positions'])
  comparisons.append({'id':sid,'AF2':a['replicate'],'OF3':b['replicate'],'epitope_AF2_OF3_Jaccard':len(ae&be)/len(ae|be) if ae|be else 0,**sym_pose(ac,at,ab,bc,bt,bb)})
summaries=[]
for sid,engine in sorted({(x['id'],x['engine']) for x in records}):
 rr=[x for x in records if x['id']==sid and x['engine']==engine]
 summaries.append({'id':sid,'engine':engine,'replicates':len(rr),'mean_ipSAE10':float(np.mean([x['binder_pair_ipSAE_10'] for x in rr])),'min_ipSAE10':min(x['binder_pair_ipSAE_10'] for x in rr),'mean_binder_pLDDT':float(np.mean([x['binder_pLDDT'] for x in rr])),'max_old_epitope_Jaccard':max(x['old_epitope_position_Jaccard'] for x in rr),'max_heavy_clashes':max(x['interchain_heavy_pairs_under1_5A'] for x in rr),'max_fold_RMSD_to_generated_A':max([x.get('binder_fold_CA_RMSD_to_generated_A',0) for x in rr])})
(r/'independent-prediction-review.json').write_text(json.dumps({'records':records,'cross_engine':comparisons,'summary':summaries},indent=2))
for x in summaries:print(json.dumps(x))

from pathlib import Path
import json,itertools,sys
import numpy as np
from Bio.PDB import PDBParser,MMCIFParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[1]
prev=p/'evaluations/competition-panel-20261122'
t=p/'runs/TL1A'
src=(t/'esmfold2-alt80-review-20261121/review_poses.py').read_text()
head=src[src.index('parser=PDBParser'):src.index('ref,refca')]
tail=src[src.index('def compare'):src.index('controls=')].replace('refca=refca,refcontacts=refcontacts','refca,refcontacts')
scope=dict(PDBParser=PDBParser,cdist=cdist,np=np,itertools=itertools,json=json)
exec(head+tail,scope)
read=lambda p:json.loads(p.read_text())
rows=[]
sid='alt80_R60K_L78Q'
original='alt80_design_3_0'
def props(s):
 a=ProteinAnalysis(s)
 return dict(GRAVY=a.gravy(),instability_proxy=a.instability_index(),charge7_4=a.charge_at_pH(7.4))
for seed in (46,47):
 ref,ca,contacts=scope['read'](prev/'TL1A'/f'seed{seed}'/original)
 d=r/'TL1A'/f'seed{seed}'/sid
 if not (d/'result.json').exists():continue
 rr,new,cc=scope['read'](d)
 _,pose,j=scope['compare'](new,cc,ca,contacts)
 gply=r/'TL1A/N133'/f'expanded-seed{seed}-joint.json'
 gly=None
 if gply.exists():
  g=read(gply)
  gly=dict(clear=all(a['target_clashes']==a['binder_clashes']==0 for a in g['representatives'].values()),
           minimum_A=min(a['nearest_binder_A'] for a in g['representatives'].values()))
 rows.append(dict(seed=seed,ref_score=ref['ipSAE']['10'],variant_score=rr['ipSAE']['10'],pose_RMSD_A=pose,contact_jaccard=j,N133_explicit=gly,contact_PAE_A=rr['contact_PAE_median_A']))
variant=read(r/'TL1A/inputs/sequences.json')[sid]
s0=read(prev/'TL1A/inputs/sequences.json')[original]
il=[]
f=r/'IL7RA/selection.json'
if f.exists():
 x=read(f)
 st=MMCIFParser(QUIET=True).get_structure('x',x['structure'])[0]
 tc,bc=sorted(st,key=len,reverse=True)
 obs=[z for z in tc if 'CA' in z]
 al=PairwiseAligner();al.match_score=3;al.mismatch_score=-2;al.open_gap_score=-6;al.extend_gap_score=-.2
 full=''.join((r/'IL7RA/esm/inputs/target.fasta').read_text().splitlines()[1:]);short=''.join(seq1(z.resname) for z in obs)
 match=al.align(full,short)[0]
 ix,iy=match.indices
 keep=(ix>=0)&(iy>=0);ix,iy=ix[keep],iy[keep]
 assert len(ix)>=175
 ref_target=np.array([obs[k]['CA'].coord for k in iy])
 xyz=np.array([z['CA'].coord for z in bc if 'CA' in z])
 assert len(xyz)==76
 for seed in (46,47):
  d=r/'IL7RA/esm'/f'seed{seed}'/x['id']
  if not (d/'result.json').exists():continue
  m=PDBParser(QUIET=True).get_structure('p',d/'model.pdb')[0]
  ca=np.array([z['CA'].coord for z in m['D'] if 'CA' in z])
  a,b=scope['fit'](ca,xyz)
  ta=list(m['A'])
  tc=np.array([ta[k]['CA'].coord for k in ix])
  u,w=scope['fit'](tc,ref_target)
  near=np.argsort(np.linalg.norm(tc@u+w-ref_target,axis=1))[:int(len(tc)*.8)]
  u,w=scope['fit'](tc[near],ref_target[near])
  complex_rmsd=scope['rms'](ca@u+w,xyz)
  ba=np.array([a.coord for a in m['D'].get_atoms() if a.element not in ('H','D')])
  epitope=[k+21 for k,z in enumerate(ta) if cdist(ba,[a.coord for a in z if a.element not in ('H','D')]).min()<5]
  n182=float(cdist(ba,[ta[182-21]['ND2'].coord]).min())
  pair=read(d/'result.json')
  il.append(dict(seed=seed,id=x['id'],ipSAE10=pair['ipSAE']['10'],parent=read(prev/'IL7RA'/f'seed{seed}/shared_face_03/result.json')['ipSAE']['10'],binder_fold_RMSD_A=scope['rms'](ca@a+b,xyz),pose_RMSD_A=complex_rmsd,epitope=epitope,N182_ND2_A=n182))
result=dict(TL1A=rows,properties={'parent':props(s0),'variant':props(variant)},IL7RA=il)
(r/'iteration-results.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result))

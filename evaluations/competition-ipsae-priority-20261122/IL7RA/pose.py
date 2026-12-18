from pathlib import Path
import numpy as np,json,sys
from Bio.PDB import PDBParser,MMCIFParser
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
case=next(x for x in json.loads((r/'pose-references.json').read_text()) if x['id']==sys.argv[1])
sid=case['id'];q=r/sid
t,b=sorted(MMCIFParser(QUIET=True).get_structure('ref',case['source'])[0],key=len,reverse=True)
ref=[z for z in t if 'CA' in z];seq=lambda rs:''.join(seq1(z.resname) for z in rs)
a=PairwiseAligner();a.match_score=3;a.mismatch_score=-2;a.open_gap_score=-6;a.extend_gap_score=-.2
def fit(x,y):
 mx=x.mean(0);my=y.mean(0);u,_,v=np.linalg.svd((x-mx).T@(y-my));i=np.eye(3);i[-1,-1]=np.linalg.det(u@v);rot=u@i@v
 return rot,my-mx@rot
data=[]
for s in (46,47,48,49):
 f=q/f'seed{s}'/sid/'model.pdb'
 if not f.exists():continue
 m=PDBParser(QUIET=True).get_structure('pred',f)[0]
 x=list(m['A']);y=list(m['D'])
 j,k=a.align(seq(x),seq(ref))[0].indices
 v=(j>=0)&(k>=0);j,k=j[v],k[v]
 xt=np.array([x[i]['CA'].coord for i in j]);yt=np.array([ref[i]['CA'].coord for i in k])
 rot,u=fit(xt,yt);ix=np.argsort(np.linalg.norm(xt@rot+u-yt,axis=1))[:int(len(xt)*.8)]
 rot,u=fit(xt[ix],yt[ix])
 d=np.array([z['CA'].coord for z in y])@rot+u-np.array([z['CA'].coord for z in b if 'CA' in z])
 ba=[z.coord for res in y for z in res if z.element not in ('H','D')]
 n=float(cdist(ba,[x[182-21]['ND2'].coord]).min())
 data.append(dict(seed=s,design_pose_A=float(np.sqrt(np.sum(d*d,axis=1).mean())),N182_ND2_min_A=n))
(r/(sid+'-pose.json')).write_text(json.dumps(data,indent=2))
print(data)

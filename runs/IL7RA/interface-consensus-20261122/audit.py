
import json,hashlib,pickle,itertools
from pathlib import Path
from Bio import SeqIO
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
import numpy as np
r=Path(__file__).resolve().parent;v=r.parent/'interface-n182-20261122';sid='interface_03'
def j(p):return json.loads(p.read_text())
af=v/'af2-complex';of=v/'of3-complex';es=v/'esmfold2-complex'
files=[af/'target.a3m',of/'target.a3m',es/'inputs/target.a3m'];assert len({f.read_bytes() for f in files})==1
sha=hashlib.sha256(files[0].read_bytes()).hexdigest()
msa=list(SeqIO.parse(files[0],'fasta'));target=str(msa[0].seq)
assert len(target)==219 and len(msa)==535 and len({str(x.seq) for x in msa})==535
seq=j(af/'sequences.json')[sid]
a=j(af/sid/'input-audit.json');assert a['lengths']==[219,80] and a['msa_sha256']==sha and a['template_atom_mask_sum']==0 and a['sequence']==seq
with (af/sid/'features.pkl').open('rb') as f:feat=pickle.load(f)
binder=np.array(feat['msa'])[:,219:];nongap=binder[(binder!=21).any(axis=1)];assert len(np.unique(nongap,axis=0))==1 and np.array_equal(nongap[0],binder[0])
o=j(of/(sid+'.server-status.json'));ch=list(o['query_summary']['queries'].values())[0]['chains']
assert [x['sequence'] for x in ch]==[target,seq] and sha in ch[0]['main_msa_file_paths'][0] and o['options']['use_templates'] is False
esm=j(es/'predictions'/sid/'result.json')
assert esm['msa_sha256']==sha and esm['binder_msa']=='query only' and es.joinpath('inputs/sequences.json').exists() and j(es/'inputs/sequences.json')[sid]==seq
prior=[x for x in j(v/'interface-review/summary.json') if x['id']==sid]
def jac(a,b):
 a,b=set(a),set(b);return len(a&b)/max(1,len(a|b))
pairs=[dict(a=[x['engine'],x['replicate']],b=[y['engine'],y['replicate']],jaccard=jac(x['contacts_uniprot'],y['contacts_uniprot'])) for x,y in itertools.combinations(prior,2)]
m=PDBParser(QUIET=True)
ref=m.get_structure('x',es/'predictions'/sid/'model.pdb')[0]
def rigid(x,y):
 xm=x.mean(0);ym=y.mean(0);u,_,w=np.linalg.svd((x-xm).T@(y-ym));d=np.eye(3);d[-1,-1]=np.linalg.det(u@w);a=u@d@w;return a,ym-xm@a
def ca(ch):return np.array([a['CA'].coord for a in ch])
def rms(x,y):return float(np.sqrt(np.mean(np.sum((x-y)**2,axis=1))))
target0,binder0=map(ca,ref)
comparisons=[]
for x in prior:
 d=v/'interface-review'/sid/(x['engine']+'_'+x['replicate'])
 c=m.get_structure('y',d/'model.pdb')[0]
 t,b=map(ca,c)
 rot,off=rigid(t,target0)
 # independently fit the binder, to separate docked position from fold.
 rb,ob=rigid(b,binder0)
 chains=list(c)
 def heavy(chain):
  a=[(v.coord,i) for i,z in enumerate(chain) for v in z if v.element not in ('H','D')]
  return np.array([x[0] for x in a]),np.array([x[1] for x in a])
 a,ai=heavy(chains[0]);q,qi=heavy(chains[1])
 it,ib=np.where(cdist(a,q)<5)
 ct=sorted(set(zip(ai[it],qi[ib]+219)))
 p=np.array(j(d/'confidence.json')['pae'])
 assert p.shape==(299,299)
 pvals=[p[i,k] for i,k in ct]+[p[k,i] for i,k in ct]
 comparisons.append(dict(contact_pair_count=len(ct),contact_PAE_median_A=float(np.median(pvals)) if pvals else None,
                         contact_PAE_lt10_fraction=float(np.mean(np.array(pvals)<10)) if pvals else 0,
                         engine=x['engine'],replicate=x['replicate'],target_rmsd_A=rms(t@rot+off,target0),binder_pose_rmsd_A=rms(b@rot+off,binder0),binder_fold_rmsd_A=rms(b@rb+ob,binder0)))
result=dict(sequence_and_MSA_concordance=True,no_templates=True,msa_rows=len(msa),msa_sha=sha,AF2_feature_binder_distinct_non_gap_rows=1,OF3_query_only_warning='recorded in prior submission log',pairs=pairs,structural_comparisons=comparisons,note='Same input sequence and MSA file; model-specific MSA encoding, sampling and confidence differ.')
(r/'input-and-pose-audit.json').write_text(json.dumps(result,indent=2))
for x in comparisons:print(x)
for group,z in [('between_ESM_and_AF_or_OF',[x['jaccard'] for x in pairs if ('ESMFold2' in [x['a'][0],x['b'][0]]) and x['a'][0]!=x['b'][0]]),('AF2_vs_OF3',[x['jaccard'] for x in pairs if {x['a'][0],x['b'][0]}=={'AF2','OF3'}])]:print(group,min(z),max(z))

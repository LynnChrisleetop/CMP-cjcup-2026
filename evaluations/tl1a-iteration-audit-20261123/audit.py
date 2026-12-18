import csv,json,itertools
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
w=Path.cwd();e=w.parent;p=e.parent
def tsv(f):return list(csv.DictReader(f.open(),delimiter='\t'))
reg={r['candidate_id']:r for r in tsv(p/'registry/candidates.tsv')}
rows=[r for r in tsv(e/'competition-ipsae-min-audit-20261123/all-evaluations.tsv') if r['target']=='TL1A']
sc={(r['id'],int(r['seed'])):r for r in rows}
parser=PDBParser(QUIET=True)
def data(d):
 m=parser.get_structure('m',d/'model.pdb')[0]
 ds=[cdist([r['CA'].coord for r in m[c]],[r['CA'].coord for r in m['D']]) for c in 'ABC']
 return ds
def contacts(d):
 return {(n,int(i),int(j)) for n,a in enumerate(data(d)) for i,j in zip(*np.where(a<8))}
def dist(a,b):
 return max(len(a & {(perm[c],i,j) for c,i,j in b})/max(1,len(a | {(perm[c],i,j) for c,i,j in b})) for perm in itertools.permutations(range(3)))
def directory(r):return (p/r['source']).parent
a='tl_solmpnn_a11e_a14r';g='tl_i79t_contact_53A'
diag=[]
for sid in [a,g,'d20_v12_02','d20_v12_07','tl_independent_px_independent_edge221_sample_1_1']:
 ref=contacts(directory(sc[sid,46]))
 for seed in [46,47,52,53]:
  if seed==53:d=e/'tl1a-trisol-holdout-20261123/seed53'/sid
  elif seed==52 and sid==g:d=e/'tl1a-solublempnn-surface-20261123/contact_retained/a100_seed52/seed52'/sid
  elif (sid,seed) in sc:d=directory(sc[sid,seed])
  else:continue
  f=d/'confidence-native.npz'
  if not f.exists():continue
  m=np.load(f)['pae_angstrom']; ds=data(d)
  vals=[]
  for i,x in enumerate(ds):
   mask=x<8
   for M in [m[i*180:(i+1)*180,540:],m[540:,i*180:(i+1)*180].T]:
    vals.append(M[mask])
  xy=np.concatenate(vals)
  diag.append(dict(id=sid,seed=seed,contacts=len(contacts(d)),jaccard46=dist(ref,contacts(d)),contact_pae_median=float(np.median(xy)) if xy.size else None,contact_pae_lt10_fraction=float((xy<10).mean()) if xy.size else None))
(w/'interface-diagnostics.json').write_text(json.dumps(diag,indent=2))
px=e/'tl1a-pxdesign-20261123/px_independent'
fold=json.loads((px/'ESM/fold-only/results.json').read_text())
short=sorted(fold,key=lambda i:(-fold[i]['plddt'],i))[:2]
compare={name:[{'id':i,'seed46_min':float(sc[i,46]['pair_min_best']),'gpu':sc[i,46]['gpu']} for i in ids] for name,ids in [('fixed_interface',[a,'tl_solmpnn_a14e']),('independent_top2_by_monomer_plddt',short)]}
(w/'matched-budget-archive.json').write_text(json.dumps(compare,indent=2))
ids=sorted(i for i,s in sc if s==46 and (i,47) in sc and i in reg)
seq=[reg[i]['sequence'] for i in ids]
groups=list(range(len(ids)))
ali=PairwiseAligner(match_score=1,mismatch_score=0,open_gap_score=-1,extend_gap_score=-0.1)
for i in range(len(ids)):
 for j in range(i):
  shared=reg[ids[i]]['origin_run_id']==reg[ids[j]]['origin_run_id']
  if shared or ali.score(seq[i],seq[j])/max(len(seq[i]),len(seq[j]))>=.65:
   old=groups[i];groups=[groups[j] if k==old else k for k in groups]
y=[];features=[]
for i,s in zip(ids,seq):
 r,t=sc[i,46],sc[i,47]
 y.append(int(float(t['pair_min_best'])>=.4 and dist(contacts(directory(r)),contacts(directory(t)))>=.6))
 features.append([len(s),*[s.count(k)/len(s) for k in 'ACDEFGHIKLMNPQRSTVWY']])
X=np.array(features);y=np.array(y);groups=np.array(groups)
pred=[]
for group in sorted(set(groups)):
 train=groups!=group;test=~train
 if len(set(y[train]))<2:continue
 model=make_pipeline(StandardScaler(),LogisticRegression(C=.1,class_weight='balanced')).fit(X[train],y[train])
 for i,v in zip(np.where(test)[0],model.predict_proba(X[test])[:,1]):pred.append(dict(id=ids[i],label=int(y[i]),group=int(group),prediction=float(v)))
summary=dict(n=len(ids),positives=int(y.sum()),groups=len(set(groups)),positive_groups=len(set(groups[y==1])),negative_groups=len(set(groups[y==0])),eligible=len(pred),predictions=pred)
if pred:
 k=min(5,len(pred))
 summary.update(k=k,model_top_k_hits=sum(x['label'] for x in sorted(pred,key=lambda x:-x['prediction'])[:k]),structure_baseline_top_k_hits=sum(x['label'] for x in sorted(pred,key=lambda x:-float(sc[x['id'],46]['pair_min_best']))[:k]))
(w/'cpu-ranker.json').write_text(json.dumps(summary,indent=2))
print(compare);print({k:v for k,v in summary.items() if k!='predictions'})

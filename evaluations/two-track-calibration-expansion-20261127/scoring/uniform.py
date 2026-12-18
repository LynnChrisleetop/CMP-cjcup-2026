import csv,json,hashlib,collections
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from strict_score import PROJECT, score_pae
here=Path(__file__).resolve().parent
def read(p, sep='\t'):
 with p.open(newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def score(a,mask):
 n=mask.sum(1)
 d=np.maximum(1,1.24*np.cbrt(np.maximum(n,19)-15)-1.8)
 return float(((mask/(1+(a/d[:,None])**2)).sum(1)/np.maximum(n,1)).max())
def calc(pae,xyz,nt,l,dcut):
 des=cdist(xyz,xyz) if dcut else None
 def pair(i,j):
  a=pae[i,j]
  x=des[i,j] if dcut else None
  lo=score(a,(a<10)&(x<dcut) if dcut else (a<10))
  a=pae[j,i]
  hi=score(a,(a<10)&(x.T<dcut) if dcut else (a<10))
  return lo,hi
 total=nt*l
 cs=[pair(slice(i*l,(i+1)*l),slice(total,None)) for i in range(nt)]
 comb=pair(slice(0,total),slice(total,None))
 return dict(chains=[{'target_to_binder':x,'binder_to_target':y,'min':min(x,y),'max':max(x,y)} for x,y in cs],
             best_pair_min=max(map(min,cs)),worst_pair_min=min(map(min,cs)),merged_min=min(comb),
             best_pair_max=max(map(max,cs)),worst_pair_max=min(map(max,cs)),merged_max=max(comb),
             grouped_directions=comb)
P=PDBParser(QUIET=True)
out=[]; skipped=[]; seen=set()
C={r['candidate_id']:r for r in read(PROJECT/'registry/candidates.tsv')}
draft={t:{r['name'] for r in read(sorted((PROJECT/'submissions'/t).glob('20*_v*'))[-1]/'sequences.csv',',')} for t in ('TL1A','IL7RA')}
for r in read(PROJECT/'registry/evaluations.tsv'):
 cid=r['candidate_id']; t=r['target_id']; pid=r['evaluation_id']; b=(PROJECT/r['summary_path']).parent
 try:
  pa=b/'confidence-native.npz'; model=b/'model.pdb'
  if not pa.is_file() or not model.is_file():raise ValueError('native_pae_or_model_unavailable')
  key=(cid,pa.resolve(),model.resolve())
  if key in seen:raise ValueError('duplicate_native_path')
  seen.add(key)
  nt,l=(3,180) if t=='TL1A' else (1,219)
  chains={}
  for chain in P.get_structure(cid,model)[0]:
   res=[x for x in chain if 'CA' in x]
   chains[chain.id]=res
  shape=[(k,len(v)) for k,v in chains.items()]
  assert seq1(''.join(x.resname for x in chains['D']))==C[cid]['sequence'],'binder sequence mismatch'
  target_fasta=(PROJECT/'evaluations/two-track-calibration-20261125/bridge'/t/'inputs/target.fasta').read_text()
  target=''.join(x.strip() for x in target_fasta.splitlines() if not x.startswith('>'))
  assert all(seq1(''.join(x.resname for x in chains[k]))==target for k in list(chains)[:-1]),'target sequence mismatch'
  with np.load(pa) as f:a=f['pae_angstrom']
  strict=score_pae(a,t,shape)
  coords=np.array([x['CA'].coord for v in chains.values() for x in v])
  scores={str(x):calc(a,coords,nt,l,x) for x in (0,8,15)}
  assert all(abs(scores['0'][k]-strict[k])<1e-12 for k in ('best_pair_min','worst_pair_min','merged_min'))
  result=b/'result.json'
  result=json.loads(result.read_text()) if result.is_file() else {}
  out.append(dict(candidate=cid,track=t,seed=r['seed'],profile=result.get('protocol','unknown'),
    evaluation_id=pid,role=r['evaluation_role'],is_draft=cid in draft[t],native_path=str(pa.relative_to(PROJECT)),
    native_sha256=hashlib.sha256(pa.read_bytes()).hexdigest(),model_sha256=hashlib.sha256(model.read_bytes()).hexdigest(),scores=scores))
 except (AssertionError,ValueError,KeyError,FileNotFoundError) as e:skipped.append(dict(evaluation_id=pid,reason=str(e)))
(here/'uniform-results.json').write_text(json.dumps(dict(rows=out,skipped=skipped,draft={k:sorted(v) for k,v in draft.items()},limitations='Distance masks use CA distances and modify per-row effective support; local diagnostic. Raw tensor order remains dependent on archived producer metadata.'),indent=2)+'\n')
data=[]
for r in out:
 y={k:v for k,v in r.items() if k!='scores'}
 for cut,a in r['scores'].items():
  for k,v in a.items():
   if isinstance(v,float):y[f'{cut}_{k}']=v
 data.append(y)
with (here/'uniform-results.tsv').open('w',newline='') as f:
 writer=csv.DictWriter(f,list(data[0]),delimiter='\t');writer.writeheader();writer.writerows(data)
print(len(out),collections.Counter(r['track'] for r in out),collections.Counter(x['reason'] for x in skipped))

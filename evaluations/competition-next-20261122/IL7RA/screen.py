from pathlib import Path
import json,os,re,time,subprocess,sys
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[2]
prev=p/'evaluations/competition-panel-20261122/IL7RA'
for _ in range(180):
 f=r/'status.json'
 if f.exists():
  status=json.loads(f.read_text())['stage']
  if status=='complete':break
  if status=='failed':raise RuntimeError('BoltzGen failed')
 time.sleep(5)
else:raise TimeoutError('generation')
parser=MMCIFParser(QUIET=True)
rows=[]
for f in sorted((r/'outputs/intermediate_designs_inverse_folded').glob('*.cif')):
 m=parser.get_structure(f.stem,f)[0]
 target,binder=sorted(m,key=len,reverse=True)
 seq=''.join(seq1(z.resname) for z in binder if 'CA' in z)
 xyz=lambda c:[a.coord for a in c.get_atoms() if a.element not in ('H','D')]
 ds=cdist(xyz(target),xyz(binder))
 rows.append(dict(id='il7_short_'+f.stem,backbone=f.stem.rsplit('_',1)[0],length=len(seq),sequence=seq,
      heavy_overlap=int((ds<1.5).sum()),contacts=int((ds<5).sum()),source=str(f),
      prelim_pass=bool(62<=len(seq)<=73 and 'C' not in seq and not re.search('N[^P][ST]',seq) and ds.min()>=1.5 and ds.min()<5)))
assert len(rows)==16,len(rows)
(r/'geometry.json').write_text(json.dumps(rows,indent=2))
selected=[]
for x in sorted(rows,key=lambda x:(not x['prelim_pass'],-x['contacts'],x['id'])):
 if not x['prelim_pass'] or any(y['backbone']==x['backbone'] or y['sequence']==x['sequence'] for y in selected):continue
 selected.append(x)
 if len(selected)==4:break
(r/'selected.json').write_text(json.dumps(selected,indent=2))
if not selected:raise SystemExit(0)
w=p/'runs/TL1A/esmfold2-calibration-20261120'
py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
for x in selected:
 d=r/'fold'/x['id'];inp=d/'inputs';inp.mkdir(parents=True,exist_ok=True)
 for k in ('target.a3m','target.fasta','ipsae-pinned.py'):
  f=inp/k
  if not f.exists():f.symlink_to((prev/'inputs'/k).resolve())
 (inp/'sequences.json').write_text(json.dumps({x['id']:x['sequence']}))
 s=(prev/'predict.py').read_text().replace('("D", 80)',f'("D", {x["length"]})').replace('299',str(219+x['length']))
 (d/'predict.py').write_text(s)
 with (d/'run.log').open('w') as log:
  subprocess.run([py,'-u',str(d/'predict.py'),str(w/'weights-xet'),x['id']],cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True,
   env=dict(os.environ,CUDA_VISIBLE_DEVICES='1',PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4',ESM_SEED='46',ESM_STATUS_FILE='status.json'))
(r/'first-pass-complete.json').write_text(json.dumps({'candidate_count':len(selected)}))

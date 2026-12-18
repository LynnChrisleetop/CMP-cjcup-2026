
from pathlib import Path
import json,collections,shutil,subprocess,os,re
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent;b=r.parents[5];old=r.parent/'pilot-20261121'
src=old/'esmfold2-complex/predictions/design_1_1/model.pdb'
shutil.copy2(src,r/'input.pdb')
p=PDBParser(QUIET=True);m=p.get_structure('x',src)[0];t,bb=list(m)
assert [t.id,bb.id]==['A','D']
assert [len(t),len(bb)]==[219,80]
seq=json.loads((old/'esmfold2-complex/inputs/sequences.json').read_text())['design_1_1']
def heavy(z):return np.array([a.coord for a in z if a.element not in ('H','D')])
t_xyz=np.concatenate([heavy(z) for z in t])
site=list(t)[182-21]
editable=[i for i,z in enumerate(bb,1) if cdist(heavy(z),t_xyz).min()<=5.0 or np.linalg.norm(heavy(z)-site['ND2'].coord,axis=1).min()<=9]
fixed=[i for i in range(1,81) if i not in editable or seq[i-1] in 'GP']
editable=[i for i in editable if i not in fixed]
assert 3<=len(editable)<=24
(r/'design-plan.json').write_text(json.dumps({'reference':'ESMFold2 seed42 alternative binding pose','editable_binder_positions':editable,'fixed_binder_positions':fixed,'target_frozen':True,'attention':'N182 sequon via explicit proxy; official target occupancy unverified'},indent=2))
out=r/'mpnn';out.mkdir(exist_ok=True)
(out/'fixed.jsonl').write_text(json.dumps({'input':{'A':list(range(1,220)),'D':fixed}})+'\n')
cmd=[str(b/'opt/boltzgen-v6-env/bin/python'),str(b/'opt/cjcup-toolkit-v14/ProteinMPNN/protein_mpnn_run.py'),'--pdb_path',str(r/'input.pdb'),'--pdb_path_chains','D','--out_folder',str(out),'--num_seq_per_target','12','--sampling_temp','0.10 0.20','--seed','2211','--batch_size','1','--use_soluble_model','--omit_AAs','C','--fixed_positions_jsonl',str(out/'fixed.jsonl')]
with (out/'run.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4'))
lines=(out/'seqs/input.fa').read_text().splitlines()
pool={}
for i,x in enumerate(lines):
 if not x.startswith('>T='):continue
 v=lines[i+1].strip()
 assert len(v)==80 and all(seq[j-1]==v[j-1] for j in fixed)
 edits=[j for j in editable if v[j-1]!=seq[j-1]]
 if not edits or 'C' in v or re.search('N[^P][ST]',v):continue
 score=float(re.search(r', score=([0-9.]+)',x).group(1))
 if v not in pool or score<pool[v][0]:pool[v]=(score,edits)
ranked=sorted(pool.items(),key=lambda q:q[1][0])
res=[dict(id='parent_1_1',sequence=seq,mutations=[])]
# Keep full redesigned interface proposals and limited changes at N182-facing positions.
for v,(score,edits) in ranked[:7]:
 res.append(dict(id=f'interface_{len(res):02}',sequence=v,mutations=edits,MPNN_score=score))
near={i for i,z in enumerate(bb,1) if np.linalg.norm(heavy(z)-site['ND2'].coord,axis=1).min()<=10}
for v,(score,edits) in ranked[:8]:
 limited=[i for i in edits if i in near]
 if not limited:continue
 sq=''.join(v[i-1] if i in limited else seq[i-1] for i in range(1,81))
 if not re.search('N[^P][ST]',sq) and all(sq!=x['sequence'] for x in res):
  res.append(dict(id=f'n182_{len(res):02}',sequence=sq,mutations=limited,source_MPNN_score=score))
 if len(res)>=11:break
(r/'proposals.json').write_text(json.dumps(res,indent=2))
print(len(pool),'unique',len(res),'selected for local assessment')

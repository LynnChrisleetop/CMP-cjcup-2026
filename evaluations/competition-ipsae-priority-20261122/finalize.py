from pathlib import Path
import json,time,hashlib,subprocess,sys,itertools
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
r=Path(__file__).resolve().parent
p=r.parents[1]
tl=r/'TL1A';il=r/'IL7RA'
def rd(f):return json.loads(f.read_text())
for _ in range(240):
 st=[]
 for f in sorted(r.glob('**/status-*.json')):
  try:st.append(rd(f)['stage'])
  except json.JSONDecodeError:pass
 if 'failed' in st:raise RuntimeError('Inference failure; see run state')
 status=tl/'status-47.json'
 if status.exists() and rd(status)['stage']=='complete' and (tl/'developability-arm/lane-complete.json').exists() and (il/'holdout-complete.json').exists():break
 subprocess.run([sys.executable,str(r/'collect.py')],check=True,stdout=subprocess.DEVNULL)
 time.sleep(20)
else:raise TimeoutError('panel not ready')
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
src=(p/'runs/TL1A/esmfold2-alt80-review-20261121/review_poses.py').read_text()
head=src[src.index('parser=PDBParser'):src.index('ref,refca')]
tail=src[src.index('def compare'):src.index('controls=')].replace('refca=refca,refcontacts=refcontacts','refca,refcontacts')
scope=dict(PDBParser=PDBParser,cdist=cdist,np=np,itertools=itertools,json=json)
exec(head+tail,scope)
compare=[]
baseline=p/'evaluations/competition-next-20261122/TL1A'
for q in (tl,tl/'developability-arm'):
 sid=next(iter(rd(q/'inputs/sequences.json')))
 for seed in (46,47):
  d=q/f'seed{seed}'/sid
  if not (d/'result.json').exists():continue
  x,a,c=scope['read'](d)
  z,b,e=scope['read'](baseline/f'seed{seed}/alt80_R60K_L78N')
  _,pose,j=scope['compare'](a,c,b,e)
  compare.append(dict(id=sid,seed=seed,ipSAE10=x['ipSAE']['10'],parent=z['ipSAE']['10'],pose_A=pose,jaccard=j,contact_PAE_median_A=x['contact_PAE_median_A'],nearest_glycosite_ND2_A=x['minimum_glycosite_ND2_A']))
(tl/'matched-comparison.json').write_text(json.dumps(compare,indent=2))
for x in rd(il/'pose-references.json'):
 subprocess.run([sys.executable,str(il/'pose.py'),x['id']],check=True)
a=rd(r/'scores.json')
panel='\n'.join(f"| {x['track']} | {x['id']} | {x['seed']} | {x['ipSAE10']:.3f} |" for x in a)
report=f'''# ESMFold2 入围优先小批复评

沿用全长测试构建、标准靶点 MSA、默认遮蔽、无模板和每种子一份预测。入围官方门槛未知。TL1A 从 alt80_R60K_L78N 的高分构象出发，固定骨架、靶点链及 60/78，SolubleMPNN 局部设计 32 个样本，得到 10 条不同提案。其中 01 取 MPNN 首选，08 取最低不稳定指数代理。IL-7Rα 复评长骨架 3_1，以及已有高分 7_1 的两个未参与选择的默认种子。

| 赛道 | 候选 | 种子 | ipSAE10 |
|---|---|---:|---:|
{panel}

同种子 TL1A 双突变对照与姿态：{compare}。IL-7Rα 结构姿态和 N182 邻近度见各候选 pose JSON。两个草稿保留，未上传或提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[r/'REPORT.md',r/'protocol.json',r/'scores.json',tl/'proposals.json',tl/'matched-comparison.json']+list(il.glob('*-pose.json'))+list(r.glob('**/result.json'))
m=r/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(x.read_bytes()).hexdigest()}  {x.relative_to(r)}\n' for x in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report)

from pathlib import Path
import hashlib,json,sys,subprocess,time
r=Path(__file__).resolve().parent
def rd(x):return json.loads(x.read_text())
for _ in range(160):
 if (r/'TL1A/decisions.json').exists() and (r/'IL7RA/confirmation-complete.json').exists():break
 subprocess.run([sys.executable,str(r/'collect.py')],check=True,stdout=subprocess.DEVNULL)
 time.sleep(20)
else:raise TimeoutError('batch')
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
tl=rd(r/'TL1A/decisions.json');s=rd(r/'scores.json')
g=rd(r/'IL7RA/geometry.json');selected=rd(r/'IL7RA/selected.json')
data=[]
for z in tl:
 a,b=z['models']
 data.append(f"| {z['id']} | {a['ipSAE10']:.3f}/{b['ipSAE10']:.3f} | {a['pose_A']:.2f}/{b['pose_A']:.2f} | {a['glycan_min_A']:.2f}/{b['glycan_min_A']:.2f} | {z['added_to_draft']} |")
tt='\n'.join(data)
il='\n'.join(f"| {x['id']} | {x['seed']} | {x['ipSAE10']:.3f} |" for x in s if x['track']=='IL7RA')
report=f'''# 候选扩增续跑

TL1A 采用完整 180 aa 三聚体、原 1024 行靶点 MSA、默认 ESMFold2 seed 46/47。原 alt80 同种子 N133 代表最近距离 6.45/6.72 Å。所有可开发性指标属于预测代理。本批显式糖链的兼容距离是两者分别筛选的代表构象，非糖占据率或亲和力。新颖性在现有 PDB、Swiss-Prot 和专利补充库核对，官方验证待定。

| 候选 | ipSAE10 | 同种子亲本姿态 RMSD Å | N133 代表最近 Å | 加入草稿 |
|---|---:|---:|---:|---|
{tt}

IL-7Rα 现有 v02 的三条保留。另生成 8 个 88–96 aa、未指定拓扑的独立骨架，共 {len(g)} 条不同序列，{sum(x['prelim_pass'] for x in g)} 条通过初筛。{len(selected)} 个不同骨架代表进行完整野生型、535 行标准 MSA 的默认 ESMFold2 复评。升入 seed47 的门槛为 seed46 的 ipSAE10≥0.20。新增结果如下。

| IL-7Rα 候选 | 种子 | ipSAE10 |
|---|---:|---:|
{il}

本批两张现有 L4 并行，无新 A100 实例。两赛道均未上传或提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[r/k for k in ('REPORT.md','scores.json','TL1A/decisions.json','TL1A/audit.json','TL1A/developability.json','TL1A/sequence-screen/novelty-summary.json','IL7RA/geometry.json','IL7RA/selected.json','IL7RA/first-pass-metrics.json')]
files+=list(r.glob('**/result.json'))
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report)

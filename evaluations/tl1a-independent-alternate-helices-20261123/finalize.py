import json,subprocess,sys,time,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent;p=r.parents[1]
def rd(x):return json.loads(x.read_text())
arms=(r/'alternate_helices',)
def status(path):
 try:return rd(path)['stage']
 except (FileNotFoundError,json.JSONDecodeError):return None
for _ in range(540):
 s=[status(d/'screen-status.json') for d in arms]
 if 'failed' in s:raise RuntimeError('A screen worker failed')
 if s==['complete']:break
 subprocess.run([sys.executable,str(r/'collect.py')],check=True,stdout=subprocess.DEVNULL)
 time.sleep(20)
else:raise TimeoutError('motif scaffold panel')
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
dev_script='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-motif-scaffold-v2-20261122/compare-developability.py'
dev_python='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
subprocess.run([dev_python,'-P',dev_script,str(r/'alternate_helices')],check=True)
ctrl={}
for sid,folder in [('alt80_design_3_0','competition-panel-20261122'),('alt80_R60K','competition-expansion-20261122')]:
 ctrl[sid]=[rd(p/'evaluations'/folder/'TL1A'/f'seed{s}'/sid/'result.json')['ipSAE']['10'] for s in (46,47)]
(r/'controls.json').write_text(json.dumps(ctrl,indent=2))
ts=[]
for d in arms:
 g=rd(d/'generated.json');s=rd(d/'selected.json');a=rd(d/'decisions.json')
 score='\n'.join(f"| {k['id']} | {k['seed46']:.3f} | {str(k.get('seed47','—'))} | {k['geometry46']['anchor_RMSD_A']:.2f} | {k['geometry46']['anchor_contact_recovery']:.2f} |" for k in a)
 ts.append(f"## {d.name}\n\n生成 {len({u['backbone'] for u in g})} 个骨架、{len(g)} 条序列。{len(s)} 条进入单链筛查，{len(a)} 条进入完整复合物复评。\n\n| 候选 | ipSAE10 seed46 | seed47 | 锚点 RMSD Å | 锚点接触恢复率 |\n|---|---:|---:|---:|---:|\n{score}\n\n第二种子与 N133、可开发性明细见 decisions.json。")
data='\n\n'.join(ts)
text=f'''# TL1A 共识接触锚定骨架重生成

固定 D22–25 与 D54–61 两段共识锚点，辅以独立的螺旋和连接区域约束。通过骨架连通、序列和单链折叠三项筛查后才进入复合物复评。标准复评用完整 180 aa 三聚体、1024 行目标 MSA、默认 ESMFold2，种子 46 初筛，接近对照并保持锚点姿态和接触的进入种子 47。通过二次门槛后才显式复核 N133 与可开发性。所有分数均是本地代理。

同协议对照为 {ctrl}。复评沿用相同的原生权重和推理参数。TL1A v04、IL-7Rα v03 及 7_1 保留，两个赛道未上传或提交。

{data}
'''
(r/'REPORT.md').write_text(text,encoding='utf-8')
files=[r/k for k in ['REPORT.md','protocol.json','controls.json','scores.json','anchor-consensus.json']]
for pat in ('*/generated.json','*/selected.json','*/decisions.json','*/ESM/seed*/*/result.json','*/N133/*/*joint.json'):files.extend(r.glob(pat))
m=r/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(x.read_bytes()).hexdigest()}  {x.relative_to(r)}\n' for x in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(text)

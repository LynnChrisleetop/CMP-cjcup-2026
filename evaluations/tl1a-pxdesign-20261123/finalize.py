import json,subprocess,sys,time,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent;p=r.parents[1]
def rd(x):return json.loads(x.read_text())
arms=(r/'px_independent',)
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
dev_script=str(r/'compare-developability.py')
dev_python='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
subprocess.run([dev_python,'-P',dev_script,str(r/'px_independent')],check=True)
ctrl={}
for sid,folder in [('tl_i79t_contact_53A','tl1a-i79t-recurrent-interface-20261123'),('tl_alt28_surface_79T','tl1a-alternate-helix-surface-20261123')]:
 ctrl[sid]={str(s):rd(p/'evaluations'/folder/'contact_retained/ESM'/f'seed{s}'/sid/'result.json')['ipSAE']['10'] for s in (46,47)}
(r/'controls.json').write_text(json.dumps(ctrl,indent=2))
pilot=rd(r/'protocol.json')
raw=rd(r/'px_independent/px-sample-audit.json')
raw_usable=sum(x['accepted'] for x in raw)
surfaces=rd(r/'px_independent/surface-audit.json')
fold=rd(r/'px_independent/ESM/fold-only/results.json')
ts=[]
for d in arms:
 g=rd(d/'generated.json');s=rd(d/'selected.json');a=rd(d/'decisions.json')
 score='\n'.join(f"| {k['id']} | {fold[k['id']]['plddt']:.1f} | {k['seed46']:.3f} | {str(k.get('seed47','—'))} | {k['geometry46']['anchor_RMSD_A']:.2f} | {k['geometry46']['anchor_contact_recovery']:.2f} |" for k in a)
 ts.append(f"## {d.name}\n\n对 {len({u['backbone'] for u in g})} 个骨架生成了 {len(g)} 条序列。{len(s)} 条进入单链筛查，{len(a)} 条进入完整复合物复评，{sum(x['gate46'] for x in a)} 条通过首轮复合物门槛。\n\n| 候选 | 单链 pLDDT | ipSAE10 seed46 | seed47 | 姿态 RMSD Å | 设计接触恢复率 |\n|---|---:|---:|---:|---:|---:|\n{score}\n\n分级结果见 decisions.json，原始表位接触比较见 surface-audit.json。")
data='\n\n'.join(ts)
text=f'''# TL1A 共识接触锚定骨架重生成

A100 上以种子 {pilot["pxdesign_seed"]} 在 TL1A 三聚体两个表面生成 {len(raw)} 个 80 aa 骨架，{raw_usable} 个通过骨架适配。适配时用三聚体链置换校正晶体与 ESMFold2 的链顺序，之后用 SolubleMPNN 配序列，ESMFold2 复评。通过骨架连通、序列和单链折叠三项筛查后才进入复合物复评。标准复评用完整 180 aa 三聚体、1024 行目标 MSA、默认 ESMFold2，种子 46 初筛，接近对照并保持锚点姿态和接触的进入种子 47。通过二次门槛后才显式复核 N133 与可开发性。所有分数均是本地代理。

远端 166/167 表面的入选骨架与 G53A 的靶点接触集合 Jaccard 为 {surfaces['distal166_sample_0']['interface_jaccard_with_G53A']:.3f}。第二个远端骨架只接触 {surfaces['distal166_sample_1']['target_site_count']} 个靶标残基，停在几何筛查。\n\n同协议对照为 {ctrl}。复评沿用相同的原生权重和推理参数。TL1A v04、IL-7Rα v03 及 7_1 保留，两个赛道未上传或提交。

{data}
'''
(r/'REPORT.md').write_text(text,encoding='utf-8')
files=[r/k for k in ['REPORT.md','protocol.json','controls.json','scores.json','anchor-consensus.json','pilot.json','designs/input_tasks.json','launch-fast.py','integrate-px.py']]
for pat in ('*/generated.json','*/selected.json','*/fold-selected.json','*/decisions.json','*/developability-review.json','*/ESM/fold-only/results.json','*/ESM/seed*/*/result.json','*/N133/*/*joint.json','*/px-sample-audit.json','*/diversity.json','*/surface-audit.json','designs/**/*_sample_*.cif'):files.extend(r.glob(pat))
m=r/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(x.read_bytes()).hexdigest()}  {x.relative_to(r)}\n' for x in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(text)

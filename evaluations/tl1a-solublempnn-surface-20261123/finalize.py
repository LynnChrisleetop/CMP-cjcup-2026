import json,subprocess,sys,time,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent;p=r.parents[1]
def rd(x):return json.loads(x.read_text())
arms=(r/'contact_retained',)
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
subprocess.run([dev_python,'-P',dev_script,str(r/'contact_retained')],check=True)
ctrl={}
for sid,folder in [('tl_i79t_contact_53A','tl1a-i79t-recurrent-interface-20261123'),('tl_alt28_surface_79T','tl1a-alternate-helix-surface-20261123')]:
 ctrl[sid]={str(s):rd(p/'evaluations'/folder/'contact_retained/ESM'/f'seed{s}'/sid/'result.json')['ipSAE']['10'] for s in (46,47)}
(r/'controls.json').write_text(json.dumps(ctrl,indent=2))
paired_path=r/'contact_retained/a100_seed52/paired-review.json'
paired=rd(paired_path)
holdout=rd(r/'contact_retained/decisions.json')
details=next(x for x in holdout if x['id']=='tl_solmpnn_a11e_a14r')
ts=[]

for d in arms:
 g=rd(d/'generated.json');s=rd(d/'selected.json');a=rd(d/'decisions.json')
 score='\n'.join(f"| {k['id']} | {k['seed46']:.3f} | {str(k.get('seed47','—'))} | {k['geometry46']['anchor_RMSD_A']:.2f} | {k['geometry46']['anchor_contact_recovery']:.2f} |" for k in a)
 ts.append(f"## {d.name}\n\n生成 {len({u['backbone'] for u in g})} 个骨架、{len(g)} 条序列。{len(s)} 条进入单链筛查，{len(a)} 条进入完整复合物复评。\n\n| 候选 | ipSAE10 seed46 | seed47 | 锚点 RMSD Å | 锚点接触恢复率 |\n|---|---:|---:|---:|---:|\n{score}\n\n第二种子与 N133、可开发性明细见 decisions.json。")
data='\n\n'.join(ts)
a=paired['tl_solmpnn_a11e_a14r']
g=paired['tl_i79t_contact_53A']
result=f'''## 结论

A11E/A14R 晋级内部备选。留出种子 52 用同一张 A100 和同一套标准输入配对复评，ipSAE10 为 {a['ipSAE']['10']:.3f}，G53A 为 {g['ipSAE']['10']:.3f}。疏水残基暴露面积占比为 {a['developability']['hydrophobic_residue_SASA_fraction']:.2%}，G53A 为 {g['developability']['hydrophobic_residue_SASA_fraction']:.2%}。留出姿态对 seed 46 的 RMSD 为 {details['holdout_pose_A']:.2f} Å，界面接触 Jaccard 为 {details['holdout_contact_jaccard']:.3f}。三个种子都存在无碰撞的 N133 糖链构象。种子 52 最近无碰撞代表构象距离为 {details['N133'][-1]['distance_A']:.2f} Å，目标相容构象中与 binder 也相容的只有 23/131。

A14E 在 seed 47 出现一处跨链重原子距离低于 1.5 Å，停在确认筛查。G53A 保留为原主力对照，I79T 保留为可开发性对照。'''
text=f'''# TL1A 固定界面的 SolubleMPNN 小试

固定 G53A 的结合界面，仅采样 11、14、33、38 四个暴露非界面位点。复评使用完整 180 aa 三聚体、1024 行标准目标 MSA 和默认 ESMFold2。种子 46 初筛，47 确认，52 留出。种子 46 和 47 的跨设备对照受硬件浮点差异影响，种子 52 的配对比较同在 A100 完成。分数和可开发性指标均为计算预测。

{result}

同协议历史对照为 {ctrl}。TL1A v04 和 IL-7Rα v03 草稿保留，两个赛道均未提交。

{data}
'''
(r/'REPORT.md').write_text(text,encoding='utf-8')
files=[r/k for k in ['REPORT.md','protocol.json','controls.json','scores.json','anchor-consensus.json','proposal/fixed.jsonl','proposal/gpu-output/seqs/reference.fa','contact_retained/a100_seed52/paired-review.json']]
for pat in ('*/generated.json','*/selected.json','*/fold-selected.json','*/decisions.json','*/developability-review.json','*/ESM/fold-only/results.json','*/ESM/seed*/*/result.json','*/N133/*/*joint.json','*/px-sample-audit.json'):files.extend(r.glob(pat))
m=r/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(x.read_bytes()).hexdigest()}  {x.relative_to(r)}\n' for x in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(text)

from pathlib import Path
import json,hashlib,subprocess,sys,time
r=Path(__file__).resolve().parent
p=r.parents[1]
def rd(f):return json.loads(f.read_text())
for _ in range(220):
 states=[]
 for d in (r/'anchored80',r/'broad90'):
  f=d/'screen-status.json'
  try:states.append(rd(f)['stage'])
  except (FileNotFoundError,json.JSONDecodeError):pass
 if 'failed' in states:raise RuntimeError('Screen failed; partial outputs preserved')
 if states==['complete','complete']:break
 subprocess.run([sys.executable,str(r/'collect.py')],check=True,stdout=subprocess.DEVNULL)
 time.sleep(20)
else:raise TimeoutError('batch')
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
ctrl={}
for sid,path in [('alt80_design_3_0','competition-panel-20261122'),('alt80_R60K','competition-expansion-20261122')]:
 ctrl[sid]=[rd(p/'evaluations'/path/'TL1A'/f'seed{s}'/sid/'result.json')['ipSAE']['10'] for s in (46,47)]
(r/'controls.json').write_text(json.dumps(ctrl,indent=2))
lines=[]
for d in (r/'anchored80',r/'broad90'):
 g=rd(d/'generated.json')
 a=rd(d/'selected.json')
 rank=rd(d/'decisions.json') if (d/'decisions.json').exists() else []
 lines.append(f"## {d.name}\n\n独立骨架 {len({x['backbone'] for x in g})}，不同序列 {len({x['sequence'] for x in g})}，通过初筛 {sum(x['prelim'] for x in g)} 条，进入默认 ESMFold2 {len(a)} 条。\n\n"+json.dumps(rank,ensure_ascii=False,indent=2))
s='\n\n'.join(lines)
text=f'''# TL1A 独立骨架小批设计

两臂去掉预设二级结构。anchored80 沿用较远的原热点，broad90 保留排除位点并去掉正热点。设计使用原归档的 2RE9 观测三聚体；对接复评使用完整 180 aa×3 和 1024 行标准靶点 MSA、默认 ESMFold2。每条先种子 46，ipSAE10≥0.50 且无严重跨链碰撞才跑 47。第二次同样 ≥0.50、两种子姿态 RMSD≤3 Å、接触 Jaccard≥0.60 后才做 N133 和可开发性检查。以上均为内部操作门槛。

同协议原对照 46/47：{ctrl}。

{s}

两张现有 L4 运行；TL1A v04 与 IL-7Rα v03 均保留，7_1 不改，未上传或提交。
'''
(r/'REPORT.md').write_text(text,encoding='utf-8')
files=[r/'REPORT.md',r/'protocol.json',r/'controls.json',r/'scores.json']
for pat in ('*/generated.json','*/selected.json','*/decisions.json','*/ESM/seed*/*/result.json','*/N133/*/*joint.json'):files.extend(r.glob(pat))
m=r/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(r)}\n' for f in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(text)

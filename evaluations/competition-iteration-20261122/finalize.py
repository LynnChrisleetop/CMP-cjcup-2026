from pathlib import Path
import json,time,hashlib,subprocess,sys
r=Path(__file__).resolve().parent
def fetch(p):return json.loads(p.read_text())
def complete(track,folder):
 for seed in (46,47):
  p=folder/f'status-{seed}.json'
  if not p.exists():return False
  try:state=fetch(p)['stage']
  except json.JSONDecodeError:return False
  if state=='failed':raise RuntimeError(f'{track} {seed} failed')
  if state!='complete':return False
 return True
for _ in range(240):
 if complete('TL1A',r/'TL1A'):break
 time.sleep(15)
else:raise TimeoutError('TL1A')
with (r/'TL1A/N133/run.log').open('w') as f:
 subprocess.run([sys.executable,str(r/'TL1A/N133/graft.py')],stdout=f,stderr=subprocess.STDOUT,check=True)
for _ in range(160):
 if complete('IL7RA',r/'IL7RA/esm'):break
 time.sleep(15)
else:raise TimeoutError('IL7RA')
for s in ('compare.py','register.py'):
 subprocess.run([sys.executable,str(r/s)],check=True)
data=fetch(r/'iteration-results.json')
assert all(len(data[k])==2 for k in ('TL1A','IL7RA'))
g=fetch(r/'IL7RA/geometry.json')
local=[]
for seed in (46,47):
 f=r/'TL1A'/f'local-{seed}.json'
 if f.exists():local+=fetch(f)
ips=fetch(r/'ipsae2/comparison.json')
commit=(r/'ipsae2/commit.txt').read_text().strip()
report=f'''# 两赛道候选迭代

## TL1A
用两个原 alt80 ESMFold2 构象的原子距离、溶剂暴露和 N133 嫁接模型选择小改动。R60 临近 N133 糖链，同时参与靶点界面，用同电荷 Lys 测试侧链几何。L78 暴露且远离靶点，用 Gln 测试降低序列疏水性。L78Q 单突变作为局部骨架对照。原 alt80 与两条原主备均保留。

- TL1A 默认 ESMFold2 双突变结果：{data['TL1A']}。
- GRAVY、instability index 与电荷代理：{data['properties']}。
- 固定骨架局部重排对照记录数：{len(local)}。见 TL1A/local-46.json 与 local-47.json，视完成情况。Rosetta 能量和序列指标只用于相对筛查。

## IL‑7Rα
BoltzGen 用独立 76 aa 骨架、无指定三螺旋模板，生成两套骨架四条序列。局部几何：{[(x['id'],x['heavy_pairs_below_1_5_A']) for x in g]}。保留 shared_face_03 原对照。新骨架设计阶段用原经核对的 3DI3 观测构建；复评用完整野生型 219 aa 靶点。
- 默认 ESMFold2 与历史同种子对照：{data['IL7RA']}。

两赛道默认复评固定种子 46/47，标准靶点 MSA、无模板、binder 无同源 MSA。所有升降分均属本地指标。

## ipSAE2
历史排名使用 Dunbrack 原版 ipsae.py v4。新引入 ipSAE2 0.1.11，commit {commit}，单独重算 8 个归档模型。默认逐链最高 ipSAE 与原 ipSAE10 数值逐项一致。TL1A alt80 的 A+B+C 对 D 合组值 0.648285/0.673223，原逐链值 0.542142/0.569235。合组用于三聚体界面诊断，原排序口径继续保留。完整方向及链映射见 ipsae2/comparison.json。

两赛道均未上传或提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[r/'REPORT.md',r/'iteration-results.json',r/'protocol.json',r/'ipsae2/comparison.json',r/'ipsae2/commit.txt',r/'IL7RA/selection.json',r/'IL7RA/geometry.json']
files+=list(r.glob('TL1A/seed*/*/result.json'))+list(r.glob('IL7RA/esm/seed*/*/result.json'))+list(r.glob('TL1A/N133/*joint.json'))
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(r)}\n' for f in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report)

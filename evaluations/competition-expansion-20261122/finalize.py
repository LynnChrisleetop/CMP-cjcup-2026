import json,time,sys,subprocess,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
def collect():
 subprocess.run([sys.executable,str(r/'collect.py')],check=True)
def rd(p):return json.loads(p.read_text())
for _ in range(280):
 if all((r/t/'confirmation-complete.json').exists() for t in ('TL1A','IL7RA')):break
 collect()
 time.sleep(30)
else:raise TimeoutError('Panel did not finish')
collect()
scores=rd(r/'scores.json')
g=rd(r/'IL7RA/geometry.json')
il=rd(r/'IL7RA/selected.json')
ls='\n'.join(f"| {x['track']} | {x['id']} | {x['seed']} | {x['ipSAE10']:.3f} |" for x in scores)
report=f'''# 长江杯扩增候选池

每赛道最多 20 个不同序列。原 TL1A 草稿 3 条、IL-7Rα 草稿 1 条，均未上传或提交。已保留全部原对照。

TL1A 三条单突变用于拆分 N133 邻近电荷与远端疏水位点影响。IL-7Rα 新做 8 个独立骨架、每个两条逆折叠序列，共 {len(g)} 条；其中 {sum(x['prelim_pass'] for x in g)} 条通过几何与序列初筛，选了 {len(il)} 个不同骨架代表作完整靶点复评。

默认 ESMFold2，标准靶点 MSA，46 初筛，47 复验。候选登记表含已运行和淘汰条目，草稿只沿用原条目。所有评分为本地入围代理。

| 赛道 | 候选 | 种子 | ipSAE10 |
|---|---|---:|---:|
{ls}

复验选择及姿态门槛见每赛道 first-pass-metrics.json。未以同一家族的近重复变体填满 20 个位置。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[r/k for k in ['REPORT.md','scores.json','protocol.json','IL7RA/geometry.json','IL7RA/selected.json','IL7RA/first-pass-metrics.json','TL1A/first-pass-metrics.json']]
files+=list(r.glob('**/result.json'))
manifest=r/'SHA256SUMS';manifest.write_text(''.join(f'{hashlib.sha256(x.read_bytes()).hexdigest()}  {x.relative_to(r)}\n' for x in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',manifest.name],cwd=r,check=True)
print(report)

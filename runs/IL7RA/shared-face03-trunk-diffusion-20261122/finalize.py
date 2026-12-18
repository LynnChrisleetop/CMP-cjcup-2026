import hashlib,json,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
sid='shared_face_03'
def read(p):return json.loads(p.read_text())
jobs=((44,44),(44,50),(50,50),(50,44),(51,51),(51,44))
a={}
full=read(r/'historical-mask-audit.json')
for seed,d in jobs:
    assert read(r/f'status-d{d}-{seed}.json')['stage']=='complete'
    v=read(r/f'd{d}-{seed}'/sid/'rng-audit.json')
    assert v['mask']['sha256']==full['full_sha256'] and v['mask']['removed']==full['full_removed']
    a[seed,d]=v['pre_diffusion']
for seed,d in jobs:
    assert a[seed,d]['native']==a[seed,seed]['native']
    assert a[seed,d]['applied']==a[d,d]['native']
assert a[44,44]['applied'] != a[50,50]['applied']
prior=r.parent/'shared-face03-mask-regions-20261122'
historical={}
for seed in (50,51):
    d=prior/f'blind-{seed}'/sid
    historical[seed]=dict(same_pre_diffusion=read(d/'rng-audit.json')['pre_diffusion']==a[seed,seed]['native'],
                          ipSAE10=read(d/'result.json')['ipSAE']['10'])
(r/'historical-comparison.json').write_text(json.dumps(historical,indent=2))
for name in ('diagnose.py','evaluate_esm.py'):
    subprocess.run([sys.executable,str(r/name)],check=True,stdout=subprocess.DEVNULL)
d=read(r/'diagnostics.json')
e={(x['seed'],x['mode']):x for x in read(r/'ESMFold2-recheck.json')}
m={(x['seed'],int(x['mode'][1:])):x for x in d['rows']}
lines=[]
results=[]
for seed,d in jobs:
    x=m[seed,d]
    ref=e[seed,f'd{d}']
    pose=min(q['pose_RMSD_A'] for q in ref['cross_engine'])
    c=x['consensus_pairs_matched']
    p,q=x['contact_PAE_A']
    u,v=x['consensus_PAE_A']
    ip=x['ipSAE10']
    lines.append(f"| {seed} | {d} | {ip:.3f} | {c}/43 | {p}/{q} | {u}/{v} | {pose:.2f} |")
    results.append(dict(trunk=seed,diffusion=d,ipSAE10=ip,nearest_A=pose,consensus=c,contact_PAE_A=[p,q],consensus_PAE_A=[u,v],passes=ip>=.3 and c>=22 and pose<=5,exact_trunk_same=a[seed,d]['trunk_sha256']==a[seed,seed]['trunk_sha256']))
(r/'results.json').write_text(json.dumps(results,indent=2))
table='\n'.join(lines)
identical={k:a[k,k]['trunk_sha256']==a[k,50 if k==44 else 44]['trunk_sha256'] for k in (44,50,51)}
import ast
tree=ast.parse((r/'evaluate_esm.py').read_text())
scope={}
exec('import numpy as np\nfrom Bio.PDB import PDBParser\nparser=PDBParser(QUIET=True)',scope)
functions=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in ('ca','compare')]
exec(compile(ast.Module(body=functions,type_ignores=[]),'pose-functions','exec'),scope)
def pair(a,b):
    def get(key):
        k,d=key
        return scope['ca'](r/f'd{d}-{k}'/sid/'model.pdb')
    return scope['compare'](get(a),get(b))
deltas=dict(same_trunk_44=pair((44,44),(44,50)),same_trunk_50=pair((50,44),(50,50)),
            same_diffusion_44=pair((44,44),(50,44)),same_diffusion_50=pair((44,50),(50,50)),
            same_trunk_51=pair((51,44),(51,51)),same_diffusion_44_51=pair((44,44),(51,44)))
(r/'pose-cross-comparisons.json').write_text(json.dumps(deltas,indent=2))
report=f'''# shared_face_03 主干与扩散随机状态交叉

上一轮 50/51 的所谓完整遮蔽只替换了前 219 个靶点 token。其余 80 个 binder token 沿用了 47，其中 10 列共有 5,340 个有效性掩码单元与完整 44 图案不同。旧图案实际移除 16,554 个单元，完整图案移除 15,486 个单元。上一轮 0/2 仅适用于混合图案。复核细节见 historical-mask-audit.json。修正前后同种子的扩散状态比较：{historical}。

本轮 6 条运行均逐元素匹配 44 的完整 299 列掩码，核对相同的 535 行 MSA、IL-7Rα 21–239 和 80 aa binder。每个主干种子照常运行，进入坐标扩散时按条件加载保存的 CPU 和 CUDA RNG 状态。哈希校验确认同一主干的原生随机状态一致，且交叉组进入扩散时使用了指定供体的状态。两次独立前向产生的主干张量字节是否一致：{identical}。字节差异可反映独立 GPU 前向的数值波动，限制严格的逐位因果比较。

共识接触定义沿用六个 AF2/OF3 参考结构至少四票、重原子距离 ≤5 Å。PAE 给出相反方向的均值。最近参考姿态按靶点稳定核心对齐计算 binder Cα RMSD。

| 主干种子 | 扩散状态来源 | ipSAE10 | 共识接触 | 实际接触 PAE Å | 共识接触 PAE Å | 最近 AF2/OF3 RMSD Å |
|---|---|---:|---:|---:|---:|---:|
{table}

各两组之间直接对齐后的 binder Cα RMSD（Å）：{deltas}。\n\n原对照保留，TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[p for p in r.iterdir() if p.is_file() and p.suffix in ['.json','.py','.md']]
files += [p for k,j in jobs for p in (r/f'd{j}-{k}'/sid).iterdir() if p.is_file()]
files += sorted((r/'states').glob('*.pt'))
mp=r/'SHA256SUMS'
mp.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',mp.name],cwd=r,check=True)
print(report,len(files),'verified')

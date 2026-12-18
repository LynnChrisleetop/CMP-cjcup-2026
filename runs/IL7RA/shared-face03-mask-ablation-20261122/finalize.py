from pathlib import Path
import hashlib,json,sys,subprocess
import numpy as np
r=Path(__file__).resolve().parent
parent=r.parent/'shared-face03-seed-audit-20261122'
sid='shared_face_03'
def read(p):
    return json.loads(p.read_text())
baseline={}
audits={}
for seed in (44,47):
    pred={}
    for mode in ('default','off'):
        assert read(r/f'status-{seed}-{mode}.json')['stage']=='complete'
        pred[mode]=r/f'{mode}-{seed}'/sid
    a,b=[read(pred[m]/'rng-audit.json') for m in ('default','off')]
    assert a['pre_diffusion']==b['pre_diffusion']
    assert a['mask']['removed']>0 and b['mask']['removed']==0
    original=parent/f'seed{seed}'/sid
    meta=read(original/'result.json')
    rerun=read(pred['default']/'result.json')
    baseline[seed]=dict(original_ipSAE=meta['ipSAE'],rerun_ipSAE=rerun['ipSAE'],
        pdb_exact=(original/'model.pdb').read_bytes()==(pred['default']/'model.pdb').read_bytes())
    with np.load(original/'confidence-native.npz') as z1,np.load(pred['default']/'confidence-native.npz') as z2:
        baseline[seed]['max_abs_PAE_diff_A']=float(np.max(np.abs(z1['pae_angstrom']-z2['pae_angstrom'])))
    audits[seed]=dict(default=a,off=b)
(r/'paired-audit.json').write_text(json.dumps(dict(baseline=baseline,rng=audits),indent=2))
for script in ('diagnose.py','evaluate_esm.py'):
    subprocess.run([sys.executable,str(r/script)],check=True)
d=read(r/'diagnostics.json')
e={(z['seed'],z['mode']):z for z in read(r/'ESMFold2-recheck.json')}
n=len(d['reference_pairs'])
assert len(d['rows'])==len(e)==4
def best(row):
    return min(z['pose_RMSD_A'] for z in e[row['seed'],row['mode']]['cross_engine'])
lines=[]
for x in d['rows']:
    a,b=x['contact_PAE_A']
    u,v=x['consensus_PAE_A']
    lines.append(f"| {x['seed']} | {x['mode']} | {x['ipSAE10']:.3f} | {x['consensus_pairs_matched']}/{n} | {a}/{b} | {u}/{v} | {best(x):.2f} |")
table='\n'.join(lines)
from Bio.PDB import PDBParser
parse=PDBParser(QUIET=True)
def coord(seed,mode):
    p=(parent/f'seed{seed}' if mode=='archive' else r/f'{mode}-{seed}')/sid/'model.pdb'
    return [np.array([z['CA'].coord for z in c]) for c in parse.get_structure('m',p)[0]]
def pose(a,b):
    x,c=a;y,d=b
    def fit(x,y):
        xm=x.mean(0);ym=y.mean(0)
        u,_,v=np.linalg.svd((x-xm).T@(y-ym))
        flip=np.eye(3);flip[-1,-1]=np.linalg.det(u@v)
        rot=u@flip@v
        return rot,ym-xm@rot
    ix=np.arange(16,209)
    rot,t=fit(x[ix],y[ix])
    ix=ix[np.argsort(np.linalg.norm(x[ix]@rot+t-y[ix],axis=1))[:154]]
    rot,t=fit(x[ix],y[ix])
    return float(np.sqrt(np.mean(np.sum((c@rot+t-d)**2,axis=1))))
paired={s:pose(coord(s,'default'),coord(s,'off')) for s in (44,47)}
cross={m:pose(coord(44,m),coord(47,m)) for m in ('default','off')}
(r/'pose-comparisons.json').write_text(json.dumps(dict(within_seed=paired,between_seeds=cross),indent=2))
for seed in (44,47):
    baseline[seed]['pose_RMSD_A']=pose(coord(seed,'archive'),coord(seed,'default'))
(r/'paired-audit.json').write_text(json.dumps(dict(baseline=baseline,rng=audits),indent=2))
checks='；'.join(f"{s} 默认组旧/新 ipSAE10 {v['original_ipSAE']['10']:.6f}/{v['rerun_ipSAE']['10']:.6f}，最大逐元素 PAE 差 {v['max_abs_PAE_diff_A']:.4f} Å，姿态 RMSD {v['pose_RMSD_A']:.2f} Å，PDB 字节一致 {v['pdb_exact']}" for s,v in baseline.items())
report=f'''# shared_face_03 MSA 列遮蔽配对消融

输入为原 219 aa IL-7Rα 胞外域（P16871-1 21–239）及原 80 aa binder，沿用 535 行靶点标准 MSA、binder 单序列和原模型参数。原 design_1_1、interface_03 和 AF2/OF3 参考保留在既有归档。

44 和 47 各在同一张 L4 分别运行默认遮蔽（0.1）和关闭遮蔽。关闭组生成同一个随机遮蔽，但向模型传回未遮蔽的输入；因此后续模块不会因少抽一次随机数而变化。每个种子内，进入扩散采样器前的 CPU 和 CUDA RNG 状态哈希分别完全一致。默认组实际移除的有效 MSA 单元格为 44 的 {audits[44]['default']['mask']['removed']} 个和 47 的 {audits[47]['default']['mask']['removed']} 个，关闭组均为 0。默认基线校验：{checks}。

共识接触为 6 个 AF2/OF3 结构中至少 4 个出现的重原子距离 ≤5 Å 的残基对。PAE 分别报告两个方向；最近 RMSD 是对齐靶点稳定核心后的 binder Cα RMSD。

| 种子 | 遮蔽 | ipSAE10 | 共识接触 | 实际接触 PAE Å | 共识接触 PAE Å | 最近参考 RMSD Å |
|---|---|---:|---:|---:|---:|---:|
{table}

同一种子默认与关闭之间的 binder 姿态 RMSD 为 44 的 {paired[44]:.2f} Å、47 的 {paired[47]:.2f} Å。44 和 47 之间，默认下相差 {cross['default']:.2f} Å，关闭遮蔽后相差 {cross['off']:.2f} Å。

组内对照估计在固定扩散随机序列下改变列遮蔽的效应。组间比较仍混合扩散、初始 pair state 以及模型其他随机步骤；不能将残余差异直接归因给扩散采样。样本为两个种子。

TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[p for p in r.iterdir() if p.is_file() and p.suffix in ['.json','.py','.md']]
files += [p for mode in ('default','off') for s in (44,47) for p in (r/f'{mode}-{s}'/sid).iterdir() if p.is_file()]
manifest=r/'SHA256SUMS'
manifest.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',manifest.name],cwd=r,check=True)
print(report,'Verified',len(files))

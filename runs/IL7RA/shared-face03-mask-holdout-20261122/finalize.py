import hashlib,json,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
sid='shared_face_03'
def read(p):return json.loads(p.read_text())
donor=r.parent/'shared-face03-mask-swap-20261122'
mask_count=read(donor/'capture-44'/sid/'rng-audit.json')['mask']['removed']
for seed in (43,49):
    assert read(r/f'status-swap-{seed}.json')['stage']=='complete'
    assert read(r/f'swap-{seed}'/sid/'rng-audit.json')['mask']['removed']==mask_count
for name in ('diagnose.py','evaluate_esm.py'):
    subprocess.run([sys.executable,str(r/name)],check=True)
d=read(r/'diagnostics.json')
e={(x['seed'],x['mode']):x for x in read(r/'ESMFold2-recheck.json')}
assert len(d['rows'])==len(e)==4
lines=[]
for x in d['rows']:
    seed=x['seed'];mode=x['mode']
    rms=min(z['pose_RMSD_A'] for z in e[seed,mode]['cross_engine'])
    a,b=x['contact_PAE_A']
    label='历史默认' if mode=='archive' else '固定 44 图案'
    lines.append(f"| {seed} | {label} | {x['ipSAE10']:.3f} | {x['consensus_pairs_matched']}/43 | {a}/{b} | {rms:.2f} |")
table='\n'.join(lines)
report=f'''# shared_face_03 固定 44 遮蔽图案的额外验证

交叉实验见 ../shared-face03-mask-swap-20261122/REPORT.md。44 与 47 交换 MSA 遮蔽图案后，高置信度随 44 的图案转移。本轮额外使用原先姿态偏移的 43 和 49，保持它们各自的运行种子，将实际 MSA 遮蔽图案固定为 44，检查高置信界面对其他采样轨迹的敏感性。

保持完整 219 aa 靶点、80 aa binder、535 行标准 MSA 和原有模型参数。默认对照来自历史归档，未记录进入扩散前的 RNG 哈希，因此本轮用于检验额外轨迹上能否复现。交叉实验提供同轮配对、RNG 校验的因果证据。固定单个经结果挑选的图案会引入选择偏差，不能将这些结果计入默认设置的盲测复现率。

| 种子 | 遮蔽图案 | ipSAE10 | 共识接触 | 跨链接触 PAE Å | 最近 AF2/OF3 RMSD Å |
|---|---|---:|---:|---:|---:|
{table}

原对照保留，TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[p for p in r.iterdir() if p.is_file() and p.suffix in ['.json','.py','.md']]
files += [p for s in (43,49) for p in (r/f'swap-{s}'/sid).iterdir() if p.is_file()]
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report,len(files),'verified')

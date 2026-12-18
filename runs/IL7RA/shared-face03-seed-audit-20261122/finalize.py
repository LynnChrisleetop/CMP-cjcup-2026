from pathlib import Path
import hashlib,json,subprocess,sys
r=Path(__file__).resolve().parent
for seed in range(46,50):
    assert json.loads((r/f'status-{seed}.json').read_text())['stage']=='complete'
for name in ['diagnose.py','evaluate_esm.py']:
    subprocess.run([sys.executable,str(r/name)],check=True)
d=json.loads((r/'diagnostics.json').read_text())
e={x['seed']:x for x in json.loads((r/'ESMFold2-recheck.json').read_text())}
assert set(e)==set(range(42,50)) and len(d['rows'])==8
lines=[]
matched=[]
n=len(d['reference_pairs'])
for x in d['rows']:
    seed=x['seed']
    rms=min(z['pose_RMSD_A'] for z in e[seed]['cross_engine'])
    if rms<=5 and x['consensus_pairs_matched']>=n/2 and x['ipSAE10']>=.3:
        matched.append(seed)
    a,b=x['contact_PAE_A']
    lines.append(f"| {seed} | {x['ipSAE10']:.3f} | {x['ipTM']:.3f} | {x['binder_pLDDT']:.1f} | {x['contact_pairs']} | {x['consensus_pairs_matched']}/{n} | {x['max_pair_jaccard']:.3f} | {a}/{b} | {rms:.2f} |")
table='\n'.join(lines)
new=[s for s in matched if s>=46]
fixed=json.loads((r/'AF2-model_1-repair.json').read_text())
assert fixed['after']['vdw_severe']==0 and fixed['after']['hard']==0
report=f'''# IL-7Rα shared_face_03 界面与种子复核

沿用 P16871-1 胞外域 21–239（219 aa）和原 80 aa binder。8 个种子使用同一份 535 行标准靶点 MSA，SHA-256 为 c4630ca68e05214c08207c09e0913d788d6e05f8a0a7a52c9d615281c004ecba，binder 仅用单序列。保留先前的 design_1_1、interface_03 与 AF2/OF3 原预测。

## 接触与置信度

重原子距离 ≤5 Å 定义残基对接触。共识接触定义为同时出现在 6 个 AF2/OF3 参考结构中至少 4 个的残基对，共 {n} 对。RMSD 为对齐靶点稳定核心后，距离最近参考的 binder Cα RMSD。Jaccard 比较的是两链残基对，最大值和最小 RMSD 可能对应不同参考。接触 PAE 按残基对取两个方向的均值。

| 种子 | ipSAE10 | ipTM | binder pLDDT | 接触对 | 共识命中 | 最大接触对 Jaccard | 接触 PAE 两方向 Å | 最小姿态 RMSD Å |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{table}

种子 44 命中 35 对共识接触，跨链接触平均 PAE 降到 2.12–2.34 Å。种子 42 和 45 虽接触邻近表位，残基配对和姿态发生偏移；种子 43 的接触对重合最低，命中的 5 对都集中在靶点 102 位。种子 44 在靶点 102、159、212 位各命中 5 对，并保留 Lys158 周边的 3 对共识接触。种子 45 有 37 对接触，但平均接触 PAE 仍在 15 Å 以上，接触数量无法单独表明姿态复现。

按本次描述性标准（最近 RMSD ≤5 Å、命中至少一半共识接触、ipSAE10 ≥0.3），新增 46–49 中复现 {len(new)}/4，全部 8 个种子中复现 {len(matched)}/8。复现种子为 {matched}。此标准用于此次对比。

核对本地实现可见，运行种子会影响坐标采样。虽然原始 MSA 一致，权重配置还启用了 0.1 的非查询行列随机遮蔽率，查询行保留。本批仍沿用原设置，未做单变量消融，无法从结果单独归因于遮蔽或采样中的某一项。

## AF2 model_1 几何

上一轮剩余的重叠是靶点 Lys158 CD 与 binder Tyr28 OH，距离 2.203 Å，范德华重叠 1.017 Å。只将 Lys158 χ2 转动 +40°，两链主链及 binder 坐标均固定。重读导出的 PDB 后距离 2.698 Å，跨链严重重叠（>0.60 Å）从 1 处降至 0，未增加筛查范围内的严重链内重叠。原 AF2 置信度沿用，修整未重新预测。

TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[p for p in r.iterdir() if p.is_file() and (p.suffix in ['.json','.pdb','.py'] or p.name=='REPORT.md')]
files.extend(p for s in range(46,50) for p in (r/f'seed{s}'/'shared_face_03').iterdir() if p.is_file())
manifest=r/'SHA256SUMS'
manifest.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
for line in manifest.read_text().splitlines():
    digest,name=line.split('  ',1)
    assert hashlib.sha256((r/name).read_bytes()).hexdigest()==digest
print(table,matched,len(files))

from pathlib import Path
import json

root = Path(__file__).resolve().parent

def read(path, default):
    file = root / path
    return json.loads(file.read_text()) if file.is_file() else default

def fmt(number, scale=3):
    return '—' if number is None else f'{number:.{scale}f}'

lines = ['# IL‑7Rα 同骨架 LigandMPNN 与 SolubleMPNN', '',
         '两套共有骨架均冻结受体及同一组界面侧链。两臂各在每套骨架抽样两条，统一前置几何、双糖链空间和本地新颖性口径。',
         '上游 LigandMPNN 在批次环境中仅修正 NumPy 移除的 np.int 别名。两个模型由同一修正后的运行器加载各自官方权重。', '',
         '| 骨架 | 模型 | 抽样 | 去重 | 几何通过 | 本地新颖性通过 | 单链通过/运行 | 完整复评次数 | 留出通过 |',
         '|---|---|---:|---:|---:|---:|---:|---:|---:|']
counts = read('stage-counts.json', {})
for backbone, arms in counts.get('paired', {}).items():
    for arm, cell in arms.items():
        lines.append(f"| {backbone} | {arm} | {cell['raw_draws']} | {cell['unique_nonparent']} | {cell['geometry_pass']} | "
                     f"{cell['novelty_pass']} | {cell['monomer_pass']}/{cell['monomer_count']} | "
                     f"{cell['complex_count']} | {len(cell['holdout_pass'])} |")
lines.extend(['', '共同骨架的静态几何与空间通过属于输入审计。完整受体预测后继续检查实际界面和糖链相容性。', '',
              '## 单链与完整复评', ''])
monomer = read('monomer/results.json', {})
if monomer:
    lines.extend(['| 候选 | 单链 pLDDT | 对设计 RMSD Å | 通过 |', '|---|---:|---:|---|'])
    for cid, row in monomer.items():
        lines.append(f"| {cid} | {fmt(row['plddt'], 2)} | {fmt(row['design_CA_RMSD_A'], 2)} | {'是' if row['passed'] else '否'} |")
comparability = read('comparability.json', {})
if comparability:
    lines.extend(['', f"完整复评共同骨架为 `{comparability['shared_backbone']}`。"])
    if not comparability['shared_backbone']:
        lines.append('筛选后没有可直接配对的同一骨架，完整结果只作候选证据。')
records = read('model-records.json', [])
if records:
    lines.extend(['', '| 种子 | 候选 | ipSAE_min | 相对同种子 7_1 | 姿态 RMSD Å | 接触 Jaccard | 双糖 | 通过 |',
                  '|---:|---|---:|---:|---:|---:|---|---|'])
    for row in records:
        pose = row.get('aligned_pose', {})
        glycan = row.get('physical', {}).get('dual_glycan_pass')
        decision = row.get('passed')
        lines.append(f"| {row['seed']} | {row['id']} | {fmt(row['scores']['AD_min'])} | "
                     f"{fmt(row.get('relative_to_7_1'))} | {fmt(pose.get('binder_rmsd_A'), 2)} | {fmt(pose.get('jaccard'))} | "
                     f"{'—' if glycan is None else '是' if glycan else '否'} | "
                     f"{'对照' if decision is None else '是' if decision else '否'} |")
decision = read('decisions.json', {})
if decision.get('qualified'):
    lines.extend(['', '完成两个独立留出的候选为 ' + '、'.join(x['id'] for x in decision['qualified']) + '。性质与新颖性后验状态见 properties。'])
elif decision:
    lines.extend(['', '本批未产生完成两枚留出的候选。'])
if records and len({row['seed'] for row in records}) == 1:
    lines.append('首筛未产生达标者，因此没有追加 121/122。')
lines.extend(['', '这是一轮小样本同骨架机制比较，分数为本地计算代理。两个赛道均保留本地草稿。', ''])
(root / 'conclusion.md').write_text(chr(10).join(lines))

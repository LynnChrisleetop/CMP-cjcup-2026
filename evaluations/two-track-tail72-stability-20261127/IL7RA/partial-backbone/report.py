from pathlib import Path
import json
r=Path(__file__).resolve().parent
def read(p,d):
    q=r/p
    return json.loads(q.read_text()) if q.is_file() else d
lines=['# IL‑7Rα 稳定骨架局部扩散对照','',
       '以已有单链 pLDDT 84.4、设计主链 RMSD 0.71 Å 的本队 85 aa 骨架为起点，固定完整受体以及 binder 两段共 10 个骨架锚点。',
       '比较 2 Å 和 5 Å 两种局部扩散设置，各限一个原型。首次运行因逆折叠存档缺 Cβ 失败。按每个残基 N、Cα、C 局部拟合，从同序列折叠结构补齐 83 个 Cβ，所有旧坐标保持。两组修复输入均通过解析检查。','']
gates=read('raw-geometry.json',[])
if gates:
    lines+=['| 原型 | 几何 | 多构象 | 双糖 | 包埋 Å² | 原始重叠 |','|---|---|---:|---|---:|---:|']
    for q in gates:
        lines.append(f"| {q['tag']} | {q['geometry_pass']} | {q['multi_conformer_support']} | {q['dual_glycan_pass']} | {q['geometry']['binder_backbone_burial_A2']:.2f} | {q['raw_hard_overlaps']} |")
else:
    lines+=['本轮尚无可核对的已转换主链几何输出。']
counts=read('stage-counts.json',{})
lines+=['',f"逆折叠序列 {counts.get('inverse_draws',0)} 条，单链通过 {counts.get('monomer_pass',0)} 条，完整复评 {counts.get('new_complex_evaluations',0)} 次。"]
rows=read('model-records.json',[])
for q in rows:
    p=q.get('aligned_pose')
    pose='' if not p else f"，姿态 RMSD {p['binder_rmsd_A']:.2f} Å，Jaccard {p['jaccard']:.3f}"
    lines.append(f"- 种子 {q['seed']}，{q['id']} 的 ipSAE_min 为 {q['scores']['AD_min']:.5f}{pose}。")
if read('decisions.json',{}).get('qualified'):
    lines+=['两枚留出通过，保留性质与新颖性后验报告。']
elif gates:
    lines+=['本次没有可晋级的候选。']
lines+=['', '草稿保持本地，未上传和提交。','']
(r/'conclusion.md').write_text(chr(10).join(lines))

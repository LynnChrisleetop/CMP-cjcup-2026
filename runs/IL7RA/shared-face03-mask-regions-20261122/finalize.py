import json,subprocess,sys,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
subprocess.run([sys.executable,str(r/'score.py')],check=True)
rows=read(r/'metrics.json')
assert sorted(x['seed'] for x in rows)==[47]*6+[50,51]
winner=read(r/'frozen-selection.json')
d=read(r/'column-differences.json')
cols={k:[c for c in v if any(a<=c<=b for a,b in winner['regions'])] for k,v in d.items() if k!='both'}
source=r.parent/'shared-face03-mask-swap-20261122'
baseline=read(source/'diagnostics.json')['rows']
references=read(source/'ESMFold2-recheck.json')
for m in ('capture','swap'):
    row=next(x for x in baseline if x['seed']==47 and x['mode']==m)
    ref=next(x for x in references if x['seed']==47 and x['mode']==m)
    row.update(mode='47 原图案（历史）' if m=='capture' else '44 全图案（历史）',nearest_A=min(z['pose_RMSD_A'] for z in ref['cross_engine']))
    rows.append(row)
table=[]
for x in rows:
    a,b=x['contact_PAE_A']
    table.append(f"| {x['seed']} | {x['mode']} | {x['ipSAE10']:.3f} | {x['consensus_pairs_matched']}/43 | {a}/{b} | {x['nearest_A']:.2f} |")
ts='\n'.join(table)
count=sum(x['passes'] for x in rows if x['mode']=='blind')
report=f'''# shared_face_03 MSA 遮蔽区域消融

沿用原 IL-7Rα 胞外域 21–239、80 aa binder 和同一份 535 行 MSA。保留原 design_1_1、interface_03 和 6 个 AF2/OF3 参考结构。遮蔽列按 UniProt 编号，用非查询行中实际由有效变无效的单元格识别。44 独有 21 列，47 独有 26 列，共同 2 列（{d['both']}）。完整列号见 column-differences.json。

以 47 的真实遮蔽图案为底板，分别替换 21–93（N）、94–166（M）、167–239（C）和两区域组合，换入 44 的对应列。筛选组进入扩散前的 CPU/CUDA 状态与原 47 一致。筛选门槛事先定义为 ipSAE10 ≥0.3、≥22 共识接触及最近参考 RMSD ≤5 Å。表中的 PAE 是两方向的平均实际跨链接触 PAE。

| 种子 | 图案 | ipSAE10 | 共识接触 | PAE Å | 最近参考 RMSD Å |
|---|---|---:|---:|---:|---:|
{ts}

三个单区域和三个双区域方案均未过筛选门槛。MC 命中 38/43，超过 44 全图案在 47 的 36/43，但实际接触 PAE 仍为 14.97/14.19 Å。由于不完全换入图案未能复现置信度，当前证据支持保留完整联合图案，尚无法定位最小有效列集。\n\n盲验前冻结的方案为 **{winner['mode']} {winner['regions']}**。它在 47 底板上增加遮蔽的 44 独有列为 {cols['only44']}，恢复的 47 独有列为 {cols['only47']}。这套联合替换在新种子 50、51 上通过 {count}/2。区域级交换能确定联合方案是否足以复现，单列必要性、充分性和区域内交互仍未分离。盲验复现率适用于冻结的图案。

TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[p for p in r.iterdir() if p.is_file() and p.suffix in ['.json','.py','.md']]
files += [p for q in r.iterdir() if q.is_dir() and (q/'shared_face_03').is_dir() for p in (q/'shared_face_03').iterdir() if p.is_file()]
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report,len(files),'verified')

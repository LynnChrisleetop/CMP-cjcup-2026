from pathlib import Path
import hashlib,json,subprocess,sys
r=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
ids=('shared_face_03','OF3_seed42_02')
for sid in ids:assert read(r/'esm'/f'{sid}.status.json')['stage']=='complete'
assert read(r/'of3/status.json')['stage']=='complete'
subprocess.run([sys.executable,str(r/'review.py')],check=True)
rows=read(r/'summary.json')
assert len(rows)==14, len(rows)
pairs=read(r/'pose-comparisons.json')
tbl='\n'.join(f"| {x['id']} | {x['engine']} {x['replicate']}{'（历史）' if x.get('archived') else ''} | {x['ipSAE']['10']:.3f} | {x['pose_RMSD_A']:.2f} | {next(d for k,d in x['glycosite_ND2_distances_A'] if k==182):.2f} |" for x in rows)
v='OF3_seed42_02'
comparison=[x for x in pairs if x['left'][0]==x['right'][0]==v and x['left'][1]=='AF2' and x['right'][1]=='OF3']
cross='\n'.join(f"| {x['left'][2]} | {x['right'][2]} | {x['pose_RMSD_A']:.2f} | {x['epitope_jaccard']:.3f} |" for x in comparison)
report=f'''# IL-7Rα 亲本与 SolubleMPNN 变体复核

两条序列使用相同 219 aa 靶点及 535 行标准 MSA。AF2 复用上一轮标准 MSA 模型 1/3。ESMFold2 同为 seed44，使用默认遮蔽。OF3 对照取既有同协议的亲本结果，变体使用 4 个种子。表中姿态 RMSD 相对于各自溯源骨架，N182 是裸 Asn ND2 至 binder 最近重原子距离，糖链代理明细单列于 summary.json。

| 候选 | 模型 | ipSAE10 | 对溯源姿态 RMSD Å | N182 最近距离 Å |
|---|---|---:|---:|---:|
{tbl}

变体两套 AF2 的姿态彼此 RMSD 3.18 Å，靶点表位 Jaccard 0.905。亲本两套 AF2 分别为 3.03 Å 和 0.842。下表直接对齐变体的 AF2 与 OF3，比较跨模型的姿态和表位。

| AF2 | OF3 | 姿态 RMSD Å | 表位 Jaccard |
|---|---|---:|---:|
{cross}

另核对了已有 RFdiffusion3 产物。两个已生成骨架属于 TL1A，四条衍生序列在 V15 已完成 AF2/OF3 标准 MSA 验证，平均 ipSAE10 为 0–0.007。本轮没有再次使用同批骨架。

TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[p for p in r.rglob('*') if p.is_file() and not p.is_symlink() and p.name!='SHA256SUMS']
m=r/'SHA256SUMS';m.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report,len(files),'verified')

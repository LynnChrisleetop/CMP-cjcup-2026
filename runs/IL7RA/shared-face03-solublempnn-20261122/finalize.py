from pathlib import Path
import json,hashlib,subprocess,sys
import numpy as np
r=Path(__file__).resolve().parent
old=r.parent/'interface-consensus-20261122'
def read(p):return json.loads(p.read_text())
stage=read(r/'validation-status.json')['stage']
assert stage in ('complete_no_variant_pass','complex_complete')
fold=read(r/'fold-summary.json')
variants=[x for x in fold if x['id']!='shared_face_03']
passed=[x for x in variants if x['passed']]
table='\n'.join(f"| {x['id']} | {x['min_pLDDT']:.1f} | {x['max_RMSD_A']:.2f} | {x['passed']} |" for x in fold)
results=[]
if stage=='complex_complete':
    scope={'__file__':str(old/'review_complex.py')}
    src=(old/'review_complex.py').read_text().split('\nrows=[]\n',1)[0]
    src=src.replace("out=r/'interface-review';out.mkdir(exist_ok=True)",f"out=Path({str(r/'interface-review')!r});out.mkdir(exist_ok=True)")
    exec(compile(src,'contact-review','exec'),scope)
    for sid in read(r/'validation-status.json')['ids']:
        x=next(x for x in fold if x['id']==sid)
        d=r/'af2-complex'/sid
        for a in read(d/'results.json'):
            m=a['model']
            with np.load(d/(m+'.npz')) as f:
                z=scope['score'](sid,'AF2',m,d/(m+'.pdb'),f['pae_angstrom'],x['backbone'],x['sequence'])
            results.append(dict(id=sid,model=m,ipSAE10=z['ipSAE']['10'],RMSD=z['pose_RMSD_A'],contacts=z['contacts_uniprot'],iptm=a['global_iptm']))
(r/'complex-summary.json').write_text(json.dumps(results,indent=2))
complex_table='\n'.join(f"| {x['id']} | {x['model']} | {x['ipSAE10']:.3f} | {x['iptm']:.3f} | {x['RMSD']:.2f} |" for x in results)
report=f'''# IL-7Rα SolubleMPNN 序列迭代

以 shared_face_03 的两个历史 OF3 构象为固定骨架进行 CPU SolubleMPNN 小试。保留靶点、binder 核心和三处优先保留的接触位点，去重得到 {len(variants)} 条新序列。AF2 两个单链模型的折叠门槛沿用最低 pLDDT ≥80 和最大 Cα RMSD ≤2.5 Å，共 {len(passed)}/{len(variants)} 条新序列通过。仅把折叠通过且最低 pLDDT 最高的变体与亲本推进到 AF2-Multimer，沿用原 535 行标准 MSA 和完整胞外域。

| 候选 | 最低 pLDDT | 最大 Cα RMSD Å | 通过 |
|---|---:|---:|---|
{table}

| 候选 | 模型 | ipSAE10 | ipTM | 结合姿态 RMSD Å |
|---|---|---:|---:|---:|
{complex_table}

本轮用于筛选候选，未取得官方评分。TL1A 草稿未提交。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
f=[p for p in r.rglob('*') if p.is_file() and not p.is_symlink() and p.name!='SHA256SUMS' and p.suffix in ('.json','.pdb','.py','.md','.fa','.npz')]
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(f)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
print(report,len(f),'verified')

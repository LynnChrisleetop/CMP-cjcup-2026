
import json,hashlib,subprocess
from pathlib import Path
from statistics import mean
r=Path(__file__).resolve().parent
read=lambda p:json.loads(p.read_text())
audit=read(r/'input-and-pose-audit.json')
rows=read(r/'interface-review/summary.json')
chosen=read(r/'validation-selection.json')
assert len(rows)==7*len(chosen)
fold=read(r/'fold-summary.json')
assert len(fold)==4
old=r.parent/'interface-n182-20261122'
parent=r.parent/'pilot-20261121'
ctrl={}
for sid,root,extra in [('design_1_1',parent,r.parent/'design-1-1-recheck-20261121/recheck.json'),('interface_03',old,None)]:
 ref=[x for x in read(root/'interface-review/summary.json') if x['id']==sid]
 if extra:ref=[x for x in ref if x['engine']!='ESMFold2']+read(extra)
 ctrl[sid]=ref
 assert {e:sum(x['engine']==e for x in ref) for e in ['AF2','OF3','ESMFold2']}==dict(AF2=2,OF3=4,ESMFold2=4)
mh=audit['msa_sha']
for d in [r/'af2-complex',r/'of3-complex',r/'esmfold2-complex/inputs']:
 assert hashlib.sha256((d/'target.a3m').read_bytes()).hexdigest()==mh
for x in chosen:
 sid=x['id'];a=read(r/'af2-complex'/sid/'input-audit.json')
 assert a['lengths']==[219,80] and a['msa_sha256']==mh and a['template_atom_mask_sum']==0
 o=read(r/'of3-complex'/(sid+'.server-status.json'))
 ch=list(o['query_summary']['queries'].values())[0]['chains']
 assert [len(z['sequence']) for z in ch]==[219,80] and mh in ch[0]['main_msa_file_paths'][0] and o['options']['use_templates'] is False
 e=read(r/'esmfold2-complex/predictions'/sid/'result.json')
 assert e['msa_sha256']==mh and e['target_msa_rows']==535 and e['templates'] is False and e['binder_msa']=='query only'
lines=['# IL-7Rα 跨模型姿态分歧与双表面小试','',
'对 interface_03 的旧结果核对了 219+80 残基的序列、同一 535 条目标 MSA、binder 单查询与无模板。原始输入的 MSA 哈希一致，各引擎内部 MSA 编码和采样可以不同。未发现错链、错序列或模板差异。对完整目标对齐后，AF2/OF3 相对 ESMFold2 的 binder 位移近 70–72 Å；单独对齐 binder 后只有约 1.3–1.9 Å。AF2/OF3 相互接触 Jaccard 为 0.52–0.81，与 ESMFold2 为 0。接触 PAE 中位数范围：ESMFold2 2.85–4.15 Å，AF2 11.38–12.37 Å，OF3 8.35–10.42 Å。证据支持模型对结合面的选择分歧；哪一种姿态真实仍无实测。','',
'从 ESMFold2 面和 AF2/OF3 共见的另一面分别发起局部 SolubleMPNN 设计，保留骨架及非界面位点。每面取两条检查独立单体折叠，每面最多选一条作盲复评。共有面局部界面能量代理为正，保留一个代表仅用作探索。两条历史对照使用同配置已归档结果。','',
'|序列|最低单体pLDDT|最大骨架RMSD Å|折叠通过|局部筛选通过|','|---|---:|---:|---|---|']
for x in fold:lines.append(f"|{x['id']}|{x['min_plddt']:.2f}|{x['max_RMSD_A']:.2f}|{x['fold_pass']}|{x['local_pass']}|")
lines+=['','|序列|AF2 平均 ipSAE10|OF3 平均 ipSAE10|ESMFold2 平均 ipSAE10|','|---|---:|---:|---:|']
for sid,rr in list(ctrl.items())+[(x['id'],[z for z in rows if z['id']==x['id']]) for x in chosen]:
 cells=[]
 for en in ['AF2','OF3','ESMFold2']:
  scores=[z['ipSAE']['10'] for z in rr if z['engine']==en]
  cells.append(f"{mean(scores):.4f} (n={len(scores)})")
 lines.append('|'+sid+'|'+'|'.join(cells)+'|')
lines+=['','|序列|引擎/重复|设计姿态 RMSD Å|N182 ND2 Å|二糖靶点相容/同时不撞 binder|','|---|---|---:|---:|---:|']
for x in rows:
 gly=next(v for i,v in x['glycosite_ND2_distances_A'] if i==182)
 ok=[z for z in x['N182_probe'] if z['target_overlap']==0]
 lines.append(f"|{x['id']}|{x['engine']}/{x['replicate']}|{x['pose_RMSD_A']:.2f}|{gly:.2f}|{len(ok)}/{sum(z['binder_overlap']==0 for z in ok)}|")
lines+=['','N182 检查使用 3DI3 其他位点的二糖和小范围扭角采样；靶点无相容探针时无法评估 binder 排斥。糖型、占据率和亲和力需要实验。三模型使用同一 MSA，复评无设计初始坐标。']
(r/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
print('\n'.join(lines))

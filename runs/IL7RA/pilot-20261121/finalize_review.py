
import json,hashlib,subprocess
from pathlib import Path
from statistics import mean
r=Path(__file__).resolve().parent
read=lambda n:json.loads((r/n).read_text())
fold=read('fold-summary.json')
rows=read('interface-review/summary.json')
choices=read('validation-selection.json')
assert len(fold)==8 and len(choices)==4 and len(rows)==28
ms=(r/'msa/target.a3m').read_bytes()
mh=hashlib.sha256(ms).hexdigest()
assert ms.count(b'>')==535
lines=['# IL-7Rα 首轮生成、折叠与复合物复评','','BoltzGen 生成 4 个骨架，每个骨架 2 条逆折叠候选。AF2 单体 models 1/3，两个模型的最低 pLDDT ≥80 且最大设计骨架 RMSD ≤2.5 Å 为项目内部单体筛选，8 条中 4 条通过，两骨架各两条。','',
'复评为野生型 P16871-1 Glu21–Asp239（219 aa）和 80 aa binder 的一对一复合物，未给候选同源 MSA 或模板。目标使用核对过的同一份 535 记录 A3M，SHA256 '+mh+'。生成使用 3DI3 观测区间，并避开晶体序列与野生型差异及预测糖基化附近区域。AF2-Multimer models 1/3、种子 42、6 recycles；OF3 种子 42–45；ESMFold2 单种子 42、20 loops、200 步。','',
'|候选|引擎|预测数|ipSAE10（均值 / 最大）|设计姿态 RMSD 范围 Å|距离最近潜在糖基位点 Å|','|---|---|---:|---:|---:|---:|']
for x in choices:
 sid=x['id']
 af=r/'af2-complex'/sid/'input-audit.json'; fa=json.loads(af.read_text());assert fa['msa_sha256']==mh and fa['lengths']==[219,80] and fa['template_atom_mask_sum']==0
 of=read('of3-complex/'+sid+'.server-status.json')
 assert of['options']['use_templates'] is False
 cc=list(of['query_summary']['queries'].values())[0]['chains']
 assert [len(c['sequence']) for c in cc]==[219,80]
 assert mh in cc[0]['main_msa_file_paths'][0]
 es=read('esmfold2-complex/predictions/'+sid+'/result.json')
 assert es['msa_sha256']==mh and es['target_msa_rows']==535 and es['templates'] is False
 for engine,num in [('AF2',2),('OF3',4),('ESMFold2',1)]:
  rr=[z for z in rows if z['id']==sid and z['engine']==engine];assert len(rr)==num
  vals=[z['ipSAE']['10'] for z in rr]; poses=[z['pose_RMSD_A'] for z in rr]; gly=min(d for z in rr for _,d in z['glycosite_ND2_distances_A'])
  lines.append(f'|{sid}|{engine}|{num}|{mean(vals):.4f} / {max(vals):.4f}|{min(poses):.1f}–{max(poses):.1f}|{gly:.2f}|')
lines+=['','姿态 RMSD 按 3DI3 实际使用的靶核心稳定 80% Cα 对齐。糖位点同时检查全序列潜在 sequon 的 ND2 距离和 3DI3 在 N49、N65、N151 的已观测二糖固定嫁接。固定嫁接有靶点自身碰撞的情景须单独标注；此筛查未预测竞赛样品真实糖型或占据率。结构单体置信度与界面相互独立。']
(r/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
print('\n'.join(lines))

from pathlib import Path
import json,csv,datetime
r=Path(__file__).resolve().parent
def read(name,default=None):
 p=r/name;return json.loads(p.read_text()) if p.exists() else default
geometry=read('geometry-summary.json',[]);selected=read('selected-backbones.json',[]);fold=read('fold-screen-summary.json',[]);complexes=read('summary.json',[]);done=(r/'validation-complete.json').exists()
txt=['# TL1A V17：稳定新表位锚点的独立 β 骨架','', '更新时间：'+datetime.datetime.now(datetime.timezone.utc).isoformat(),'','状态：'+('全部复合物预测与结构复核已完成。' if done else '进行中；缺失结果不等于失败或零分。'),'','## 设计与筛选','', '使用 RFD3 seed 1701/1702，对三个跨模型稳定的新表面设置热点；共 12 个从头设计，binder 长度 80 aa。保留目标三聚体核心坐标固定。新锚点为 UniProt 221/222、232/233、129/130。原163–170区段在OF3中低置信度，稳定核心对齐后与晶体有明显偏差，故不再作为固定设计锚点；证据见 unstable-epitope-audit.json 与 target-stability-evidence.json。','', '原点使用局部表面法向构造；过近的原点在生成前外移，详细坐标在 inputs/geometry-conditions.json。没有使用旧 binder 的坐标作为生成模板。','', '|骨架|条件|β/α 残基|最小链间骨架距离 Å|与旧 β 骨架 RMSD Å|几何通过|进入序列设计|','|---|---|---:|---:|---:|---|---|']
ids={x['id'] for x in selected}
for x in geometry:txt.append(f"|{x['id']}|{x['condition']}|{x['beta_residues']}/{x['helix_residues']}|{x['minimum_interchain_backbone_distance_A']:.2f}|{x['fold_RMSD_to_V14_beta_A']:.2f}|{x['geometry_pass']}|{x['id'] in ids}|")
txt+=['','门槛：生成结构 β 残基 ≥24 且多于 α 残基；目标 RMSD <0.5 Å；链间骨架距离 ≥1.8 Å；合理 CA 步长；至少 5 个目标接触残基，必须同时接触指定的两个稳定锚点，旧主选表位接触占比 ≤25%，并与已知糖基化位点ND2及不稳定环CA至少相距8 Å。后两项仅为几何筛选，不能证明真实糖链无碰撞。选中的骨架之间、与旧 β 骨架 CA RMSD 均 ≥2.5 Å。拒绝原因另见 geometry-admission-reasons.json。','', '## 折叠筛选','', 'SolubleMPNN 分别在复合物和单体环境设计，温度 0.1/0.2，保留符合序列条件的 RFD3 原生序列。筛选条件和所有被测序列均留档，未只保存成功项。','', 'AF2 单体 models 1/3、seed42、6 recycles，仅 query MSA，无模板、无初始坐标。两模型均需 pLDDT ≥80、设计骨架 CA RMSD ≤2.5 Å、β 残基 ≥20 且多于 α 残基。通过后最多选 3 个不同骨架，优先覆盖不同接近方向；同骨架中，若最低 pLDDT 差距不超过 5，优先复合物环境或原生序列。','', '|序列|设计环境|最低 pLDDT|最大骨架 RMSD Å|折叠通过|','|---|---|---:|---:|---|']
for x in fold:txt.append(f"|{x['id']}|{x['context']}|{x['minimum_monomer_pLDDT']:.2f}|{x['maximum_monomer_RMSD_A']:.2f}|{x['fold_gate_pass']}|")
txt+=['','## 标准目标 MSA 复合物复核','', '目标为 180 aa ×3，binder 为80 aa。AF2-Multimer v3 models1/3、seed42、6 recycles；OF3 seeds42–45，每seed一个样本。目标 MSA 1024行，SHA256 5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0；binder仅自身序列。无模板，无设计初始坐标。','', '原主选 d20_v12_02、备选 d20_v12_07、alt80_design_3_0 均保留，沿用本次任务 V16 同一模型版本和参数新跑的冻结结果作对照，不重复计为V17新预测。以 binder–target ipSAE 和结构一致性复核，不以目标三聚体主导的全局 ipTM 判定结合。','', '|序列|引擎|数量|平均 ipSAE10|平均 binder pLDDT|平均骨架 RMSD Å|平均姿态 RMSD Å|','|---|---|---:|---:|---:|---:|---:|']
flat=[]
for x in complexes:
 for engine in ['AF2','OF3']:
  z=x[engine];vals=[x['id'],engine,str(z['n'])];row={'id':x['id'],'engine':engine,'n':z['n']}
  for field in ['ipSAE10','binder_pLDDT','binder_fold_CA_RMSD_to_design_or_control_A','binder_pose_CA_RMSD_to_design_or_control_A']:
   vals.append(f"{z[field]['mean']:.3f}" if field in z else '待完成')
   if field in z:
    for stat,value in z[field].items():row[field+'_'+stat]=value
  txt.append('|'+ '|'.join(vals)+'|');flat.append(row)
if flat:
 keys=list(dict.fromkeys(k for x in flat for k in x))
 with (r/'comparison.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(flat)
txt+=['','新序列 RMSD 相对各自 RFD3 设计；旧对照相对 V13 OF3 seed42 参考，参考定义不同。姿态 RMSD 在目标三聚体核心对齐和链置换后计算。另在 structural-review.json / summary.json 保存去除最大20%目标残差后的稳定核心姿态RMSD，以检查不确定靶点环对全核心对齐的影响；该补充不改变任何置信度评分。','', '## 运行与边界','', '骨架生成与 AF2 使用现有两张 L4，OF3 使用已有远程服务；本轮未新开 A100。单个 RFD3 设计约一分钟，运行时观测显存约21.6 GB。','', '沿用 V16 修复后的统计流程；此次关键调整是将不确定的靶点环区锚点换成跨模型位置更一致的表面锚点。当前轮与 V16 的输出分别保存，未覆盖旧设计。','', '所有判断均为计算证据，尚无实验结合验证。若做本地新颖性筛选，参考集沿用 V11 冻结数据库，不等同于赛事官方通过。未显式建模糖链，糖基化位点邻近度不能当作实际糖链碰撞结论。']
burial=read('design-interface-burial.json',[])
if burial:
 txt+=['','## 模板界面埋藏面积','', '按原生 RFD3 侧链计算的几何指标，不代表重设计序列的实际能量或亲和力；Shrake–Rupley，200点/原子，探针1.4 Å。','', '|骨架|binder埋藏SASA Å²|占binder总SASA|','|---|---:|---:|']
 for x in burial:
  if x['group']=='V17_native_design':txt.append(f"|{x['id']}|{x['binder_buried_SASA_A2']:.1f}|{x['binder_fraction_SASA_buried']:.1%}|")
decision=read('decisions.json')
if decision:
 txt+=['','## 本轮决策','']+['- '+s for s in decision['conclusions']]
(r/'REPORT.md').write_text('\n'.join(txt)+'\n')
print('report updated',len(geometry),len(fold),len(complexes),done)

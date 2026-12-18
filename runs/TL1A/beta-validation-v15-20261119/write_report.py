from pathlib import Path
import json,csv,datetime
r=Path(__file__).resolve().parent;b=r.parent;res=b/'beta-rescue-review-v15-20261119'
def get(p,default=None):return json.loads(p.read_text()) if p.exists() else default
main=get(r/'summary.json',[]);rescue=get(res/'summary.json',[])
rows=[]
for group,items in [('original_panel',main),('sequence_rescue',rescue)]:
 for item in items:
  for engine in ['AF2','OF3']:
   x=item[engine];row={'group':group,'id':item['id'],'engine':engine,'replicates':x['n']}
   for k,v in x.items():
    if k!='n':
     for stat,value in v.items():row[k+'_'+stat]=value
   rows.append(row)
keys=list(dict.fromkeys(k for row in rows for k in row))
with (r/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
done=bool(get(r/'validation-complete.json')) and bool(get(res/'validation-complete.json'))
txt=['# TL1A 新表位 β 骨架验证 V15','', '更新时间：'+datetime.datetime.now(datetime.timezone.utc).isoformat(),'', '状态：'+('预测与结构复核已完成。' if done else '进行中；以下为已完成结果，缺失结果不按失败或零分处理。'),'', '原主选 d20_v12_02、备选 d20_v12_07 和 alt80_design_3_0 均保留。新 β 候选不能仅凭生成模型、单体折叠或全复合物 ipTM 晋级。','', '## 统一验证设置','', '- AF2-Multimer v3：models 1、3，seed 42，6 recycles，无模板、无初始设计坐标。','- OF3/OpenBind：seeds 42–45，每 seed 1 sample，目标三聚体 180 aa × 3，binder 80 aa。','- 目标 MSA：1024 条，SHA256 5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0；binder 仅 query，不伪造配对同源序列。','- 界面使用 binder–target 对的 ipSAE（PAE/距离截断 10 Å），不以目标三聚体主导的全局 ipTM 替代。','- 本地 AF2 使用已有两张 L4；OF3 使用已有远程服务。本任务未新开 A100 实例。','', '## 复合物结果','', '|序列|引擎|已完成数|平均 ipSAE10|平均 binder pLDDT|平均骨架 RMSD Å|平均姿态 RMSD Å|','|---|---|---:|---:|---:|---:|---:|']
for row in rows:
 vals=[row['id'],row['engine'],str(row['replicates'])]
 for k in ['ipSAE10_mean','binder_pLDDT_mean','binder_fold_CA_RMSD_to_design_or_control_A_mean','binder_pose_CA_RMSD_to_design_or_control_A_mean']:vals.append(f'{row[k]:.3f}' if k in row else '待完成')
 txt.append('|'+ '|'.join(vals)+'|')
txt+=['','新 β 和修复序列的 RMSD 相对原 RFD3 β 设计；三条旧对照相对 V13 OF3 seed42 参考结构，二者参考定义不同。姿态 RMSD 先对齐目标核心并枚举三聚体链置换。','', '## 已执行的优化','', '固定新表位 β 骨架，使用 SolubleMPNN 分别在单体和目标复合物环境生成 64 条提案；按温度/环境分层、序列去重和疏水性限制筛选 8 条。单体 AF2 models 1、3 加两个原新表位序列及两个原对照，共 24 个结构。','', '用于进入复合物复核的操作门槛为两模型 pLDDT 均 ≥80、CA RMSD 均 ≤2.5 Å。3 条通过：v15_rescue_01、02、04；目标复合物环境设计的 4 条均未通过该门槛。选择 01（最低置信度最稳）与 04（较低 GRAVY）进入标准目标 MSA 复合物验证。单体结果不是结合证据。','', '|修复序列|双模型最低 pLDDT|最大骨架 RMSD Å|GRAVY|','|---|---:|---:|---:|']
selection=get(r/'fold-rescue/complex-selection.json',{}).get('selected',[])
for x in selection:txt.append(f"|{x['id']}|{x['minimum_monomer_pLDDT']:.3f}|{x['maximum_monomer_RMSD_A']:.3f}|{x['GRAVY']:.3f}|")
txt+=['','单体环境重新设计改变了原设计界面的多个残基；折叠改善可能牺牲原界面，必须以复合物复核结果决定，不把单体门槛当作候选合格门槛。','', '## 故障与恢复','', '初次 OF3 过程中，另一个已授权部署任务将服务更新至 v1.2.0，出现 HTTP 503；恢复后未完成任务 26141f5242c5 返回 404。保留旧版已下载的 8 个结构，不将其与新版结果混算。新版重新验证完整 7 条面板，每次提交核对模型与代码指纹；GET 状态查询对临时网络错误进行有界重试，POST 提交不盲目重试。','', '新版指纹：source-sha256:a0f267b02688aeb1e854018d279ae52222a9cf5b99de6b54ed0cb42ca5574e23；模型 openbind-2025-06-30-174k。','', '## 筛选范围与限制','', '本地新颖性筛选沿用 V11 冻结的 PDB、Swiss-Prot 和专利补充参考集，结果见 sequence-screen。无命中或无高相似告警不等于官方新颖性通过。GRAVY、pI 和 instability index 仅为序列指标，不能证明表达、溶解性或稳定性。','', '未显式建模糖链；糖基化位点邻近度不是实际糖链碰撞结论。未进行实验结合测定，暂无实验合格候选。','', '## 文件','', '- 本目录：plan.json、comparison.csv、structural-review.json、summary.json、fold-rescue/。','- 可复用单体折叠序列：fold-rescue/foldable-beta-scaffolds.fasta 与 .json；仅作骨架储备，不是已验证 TL1A binder。','- 原始 AF2：../af2-beta-v15-20261119/；修复 AF2：../af2-beta-rescue-v15-20261119/。','- 统一新版 OF3：../of3-beta-v15-postdeploy-20261119/；修复 OF3：../of3-beta-rescue-v15-20261119/。','- 修复评分与序列筛选：../beta-rescue-review-v15-20261119/。','- 部署前 8 个 OF3 结构归档：../of3-beta-v15-20261119/。','- 每个预测保留原始结构、置信度、PAE、输入、模型参数、链/残基映射与日志。']
decision=get(r/'decisions.json')
if decision:
 txt+=['','## 本轮决策','']
 txt+=['- '+x for x in decision['conclusions']]
 txt+=['','后续优先方向：'+decision['next_direction']]
(r/'REPORT.md').write_text('\n'.join(txt)+'\n')
print('report updated, complete=',done)

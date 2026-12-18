# TL1A 标准 AF2-Multimer 目标 MSA 复核与 V9 优化
日期：2026-11-18；全部任务完成，结果仅代表计算预测。

## 决策
保留 d20_v8_03 为主线，d20_v9_02 为稳定性优化备选，停止扩展 d20_v9_01。尚无完整通过项目现有筛选的候选，没有降低阈值。
标准目标 MSA 下，AF2 已支持与 OF3 接近的结合模式。上一轮“AF2不支持界面”的结论仅适用于当时 query-only/自定义诊断流程，不能代表本轮标准验证。
v9_02 在五个匹配模型中四个改善、一个退步；平均 binder pLDDT 从78.80小幅升至79.63，但不能认定全面优于v8_03。

## 标准流程及修复
共享目录独立部署 ColabFold 1.5.5 / alphafold-colabfold 2.3.6，复用既有JAX GPU环境和Multimer v3权重。原BindCraft环境未变，两个wheel中的Python源码逐一核对未修改。
使用原生 generate_input_feature/process_multimer_features、模型内 MSA 抽样/聚类/特征生成及原生 RunModel，不是此前自定义128行张量注入。
TL1A 164 aa ×3，binder 80 aa；目标1,024条既有真实MSA，binder单序列；无结构模板、无复合物初始坐标、无dropout。模型1–5，seed42，6次recycling，未按分数提前退出。
目标三份MSA块一致；不伪造target–binder同源配对。序列/链长度/实体核对通过。MSA填充行按原生msa_mask排除后，binder只有一条唯一序列。
依赖下载代理故障已通过直连解决；几何分析器的硬编码链标签假设已修复。无未处理的推理错误。
原生assembly asym_id为1..4，本包装器保留它们，PDB标签因此为B/C/D/E，binder是E。模型使用链身份相等关系，统一偏移不影响推理；分析按已核对的链顺序/序列映射。代表结构另导出为A/B/C/D，详见native-wrapper-audit.json与pdb-chain-mapping.json。
ColabFold输出概率为float16；由其在float32下重建binder专属iPTM，并逐模型验证重建全局iPTM与原生结果误差<0.002。全复合物iPTM不作为binder证据。

## 全部 AF2 结果
iPTM为每模型最大的target–binder链对值；pLDDT为binder平均，0–100。

| 序列 | 模型数 | binder链对iPTM范围 | 平均binder pLDDT | pLDDT≥80模型数 |
|---|---:|---:|---:|---:|
| parent | 5 | 0.557–0.676 | 70.67 | 0 |
| d20_v8_03 | 5 | 0.661–0.810 | 78.80 | 2 |
| d20_v9_01 | 2 | 0.652–0.696 | 73.75 | 0 |
| d20_v9_02 | 5 | 0.720–0.809 | 79.63 | 1 |

v8_03相对原始parent在五个模型上均改善界面评分和binder pLDDT，平均分别提高约0.114和8.13分。
v8_03与OF3的binder自身CA RMSD约0.94–1.04 A；考虑三聚体对称性的结合位置RMSD约1.57–3.44 A，其中模型4/5约1.6 A。这里只是预测间一致性，不是实验验证。
三个v8_03模型仍低于80分，较弱部分集中于第二连接环与第三螺旋。80分为项目既有内部筛选条件，不宣称赛事官方要求。

## 严格目标 MSA 对照
相同v8_03序列、model_1_multimer_v3、seed42、6次recycling、无模板，仅改变目标MSA：
- 有真实MSA：target pLDDT 85.89；binder链对iPTM 0.736；目标相对实验结构RMSD 3.60 A。
- query-only：target pLDDT 33.90；binder链对iPTM 0.071；目标RMSD 16.52 A。
目标MSA对当前设置至关重要。query-only低界面分数伴随目标自身结构预测失败，不能作为孤立的binder阴性结果。这解释了之前差异的重要来源，不代表已解释全部模型差异。
旧Boltz2也是query-only，不能视为已完成同条件Boltz2交叉验证。

## 针对性优化
固定v8_03前51位和全部接触界面，只在52–80非接触区域用SolubleMPNN采样，最多4个替换；MPNN分数不等于亲和力。
- v9_01：N56E/A62K/K76E/E79K。预设AF2模型1/3均退步，停止扩展。
- v9_02：N56E/K57E/E61K/A62K。预设模型改善后补齐全部五模型。
v9_02的模型1/3平均第三螺旋pLDDT从69.19升至74.06，但第二连接环从58.90降至57.64，连接环问题没有解决。
v9_02在模型1/2/3/4改善，模型5从83.93降至79.68，不能只报告前四个模型。五模型平均79.63，仍低于80。
v9_02四个OF3种子链对iPTM为0.724–0.733、binder pLDDT为89.83–89.99，双种子位置RMSD为0.40/0.55 A。结合模式保留，OF3置信度略低于v8_03；暂作为备选。

## 几何修整与代表结构
原始PDB/NPZ保留。v8_03 AF2模型5的2处<1.5 A近接经侧链修整消除，最近重原子距离2.41 A；v9_02模型4修整后最近距离2.41 A。均固定序列、骨架和刚体位置，CA最大位移0。
修整不是独立结合验证；原始预测置信度未被重新计算，也不将Rosetta能量当作亲和力。
- v8_03原始代表：d20_v8_03/model_4_canonical_ABCD.pdb
- v8_03修整结构：refine_v8_03_model5/sidechain_refined.pdb
- v9_02修整结构：refine_v9_02_model4/sidechain_refined.pdb
- v9_02 OF3参考：references/of3_v9_02_seed42.pdb

## 复现与后续
本轮完成18个AF2预测、6个OF3预测及2个代表结构的侧链修整。产物完整性、序列/链/MSA掩码、输出分数和OF3下载SHA256已验收。
decision-table.csv为逐模型决策表；completion-review.json含完整比较；geometry-review.json含几何指标；matched-MSA-ablation.json记录严格对照；各序列目录保留features.pkl、PDB/NPZ、状态和日志。
后续优先探索第二连接环/螺旋连接处的骨架与序列协同设计。现有4点电荷替换只有有限收益，不继续盲目扩展。保留标准目标MSA验证，不用query-only作为最终判据；完整物理、新颖性筛选和实验结合证据仍待完成。

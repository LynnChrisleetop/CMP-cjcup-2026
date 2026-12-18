# TL1A V11：保持双 Pro 环构象的界面置信度优化

本轮完成 5 条新序列、13 个新 AF2 预测、24 个新 OF3 预测。新增 OF3 中含原 v10_05 的两个配对确认种子。旧 v8_03、v9_02、v10_02、v10_04、v10_05 原序列和原始结果均未修改，复用 25 个 AF2 与 20 个 OF3 控制预测。

结论：v11_05 = v10_05 + E57K，保留为探索性备选，尚不足以替换 v10_05。保留 P54/P55 和 E56，仅回退第 57 位。优势是小幅、部分恢复 OF3 置信度；没有恢复到 v8/v9 早期对照水平，也没有证明实验结合或完成全部赛事资格筛选。

|配对比较|v10_05|v11_05|
|---|---:|---:|
|AF2 binder pLDDT 均值，5 模型|87.37|87.97|
|AF2 binder pLDDT 范围|84.91–88.78|86.34–88.73|
|AF2 pair iPTM 均值，5 模型|0.823|0.828|
|OF3 pair iPTM 均值，同 6 种子|0.677|0.686|
|OF3 binder pLDDT 均值，6 种子|86.83|87.19|
|OF3 环 pLDDT 均值，6 种子|68.90|68.94|
|AF2–OF3 环 RMSD 中位数 Å，5×6 比较|0.781|1.149|
|AF2–OF3 环 RMSD 范围 Å|0.284–1.770|0.325–1.924|

配对 OF3 界面 iPTM：筛选 seeds 42–45 的平均差值 +0.01086；未参与选突变的 seeds 46–47 平均差值 +0.00389；全部六种子均值差 +0.00854，其中 5/6 提高。seed 46 略降，不能宣称每个种子都改善。初始四种子绝对均值约 0.685→0.696；加入新种子后双方绝对均值降低，应该比较相同种子集合，不能拿新六种子均值直接对比旧四种子均值。

本轮最初为 2×2 成组回退：环出口 E56N/E57K、第三螺旋起始 K61E/K62A，以及组合回退，双 Pro 与界面前半段 1–51 固定。发现成组环回退提高 OF3 分数却使环构象不一致，随后拆成 E56N 和 E57K 单点。E56N 单点不利；E57K 保留了更好的两项目标平衡。这是模型证据支持的局部选择，不是盐桥或亲和力机制的实验证明。

|候选|相对 v10_05 的变化|AF2 模型数|OF3 种子数|OF3 pair iPTM 均值|跨模型环 RMSD 中位数 Å|结论|
|---|---|---:|---:|---:|---:|---|
|d20_v11_01|E56N, E57K|2|4|0.710|2.246|Reject expansion: OF3 gain sacrifices loop convergence|
|d20_v11_02|K61E, K62A|2|4|0.685|0.661|Keep as ablation only: loop retained, no OF3 gain|
|d20_v11_03|E56N, E57K, K61E, K62A|2|4|0.678|2.766|Reject: OF3 confidence and loop agreement worse|
|d20_v11_04|E56N|2|4|0.667|1.378|Reject: E56N lowers OF3 confidence and loop agreement|
|d20_v11_05|E57K|5|6|0.686|1.149|Keep as exploratory variant; does not meet all predeclared preferred gates|

v11_05 对同种子 v10_05：考虑目标三聚体对称性后，binder 界面前半段 Cα RMSD 0.062–0.086 Å，预测目标接触残基集合 Jaccard 0.913–1.000。总体预测位置保留；接触集合按 4.5 Å 重原子距离定义，不能当作实验表位。环 RMSD 则先对齐 binder 环外残基 1–51、59–80，再比较 52–58 位。

对照扩展的边界：v10_05 旧报告的跨模型环差异 <1 Å 来自四个种子。本轮增加 46/47 后，对照最大差异扩大；这是新采样结果，不应继续把旧四种子结论描述为所有随机种子都成立。

验证门槛：预先记录平均 OF3 pair iPTM 优于 v10_05、跨引擎环中位数 ≤1 Å，优选最大值 ≤1.5 Å；并检查 AF2 binder pLDDT ≥80 和环连接几何。v11_05 是否满足这些优选条件：False。五个 AF2 的局部 C–N 1.15–1.50 Å 检查是否均通过：True。该门槛是本轮内部筛选条件，不是赛事官方合格标准。

参数：与对照相同的标准目标 MSA（1024 输入行）；目标 164 aa×3，binder 80 aa，binder 仅 query。AF2 使用原生 ColabFold 1.5.5 / alphafold-colabfold 2.3.6 Multimer-v3；seed 42、6 recycles，无模板、无初始坐标、无 dropout。初筛模型 1/3，优先候选补齐 1–5。OF3 初筛 seeds 42–45，优先候选与原 v10_05 追加配对 46/47。目标 MSA SHA256：d85b07f9400f620a400e9d830564436a9b27e0b2f9935e975e4beafb6238a370。

为使用两张 L4，v11_05 的 AF2 1/3 与 2/4/5 在隔离输出目录执行；合并前逐项确认全部输入特征数组完全一致、模型编号互斥、种子与 recycle 相同。两套源结果均保留，chunk-merge.json 记录合并审计。没有改变模型参数来获得分数提升，也没有把局部精修坐标输入预测器。

运行及结构处理：本轮未遇到 AF2/OF3 推理失败。v11_05 的固定 model_1 代表结构有一个 <1.5 Å 跨链侧链重原子碰撞；只优化侧链后消除，序列不变，所有 Cα 位移为零。原始预测完整保留，精修不改变原始置信度，也不是独立结合验证。原 AF2 链 B/C/D/E 的派生导出标准化为 A/B/C/D，binder 为 D。

结果入口：candidate-summary.csv、AF2-decision-table.csv、OF3-decision-table.csv、loop-geometry-review.json、OF3-loop-convergence.json、interface-retention.json、completion-review.json、final-input-validation.json。代表结构在 representatives/d20_v11_05，序列见 candidates-and-controls.fasta。

后续优先方向：保留 E56 和双 Pro 骨架约束，v11_05 与 v10_05 并行作为起点。若继续追求更明显的 OF3 界面置信度恢复，应依据接触位置与局部结构重新选择小范围界面/支撑位点，避免重复成组回退或单纯延长计算。当前只支持小幅计算改进，实验结合、可开发性及完整新颖性/赛事资格仍需另行验证。

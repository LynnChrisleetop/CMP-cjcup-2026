# IL‑7Rα 本轮分支

`property-review/family-property-recheck.json` 及同名 TSV 复核归档种子 61–63。f847376e8d 在留出 62/63 相对独立亲本的疏水暴露分别下降 7.53 和 8.38 个百分点。其 pH 7.4 序列电荷估计为 −5.44，亲本为 −1.45。二者在两次留出结构中的最大外露负离子邻域都包含三个残基。N182 的近端糖链构象筛选有相容结果，尾端 His、胶体自缔合与试剂实际糖型保留为实验不确定项。现有性质备选仍有依据。本轮性质检查未触发单因素补做。

`property-review/archived-low-directional-pae.json` 在相同设计接触集合上分别统计两个 PAE 方向。留在复评姿态中的接触置信度中位数约 3.6–3.8 Å，低于 10 Å 的条数覆盖全部保留接触。7_1 在自己的接触集合约 1.25–1.29 Å，结果支持比较界面定位信心和整体评分支持，而不是把较低分数当作完全丢失接触。

`design.yaml` 约束完整 Glu21–Asp239 受体的 D2 暴露区，UniProt 锚点为 172、175、176、177。锚点远离已复现的较强家族表位，利用公开 3DI3 和 7OPB 核对表面可及性和已知结构足迹。所有 binder 由本地工具生成。GPU 由批次主 agent 排队，`run-generation.sh --check-only` 仅做本地 CPU 输入校验，`run-generation.sh` 生成三种骨架。根批次的 `evaluate.py` 统一处理单链筛查、复合物首筛及留出。若有达到两次留出门槛的候选，可运行本目录 `review_alt_properties.py` 检查原始复评中的替代表位、潜在糖链与尾端风险。

[3DI3 公开结构](https://www.rcsb.org/structure/3DI3) · [7OPB 公开结构](https://www.rcsb.org/structure/7OPB) · [SURFACE‑Bind P16871](https://surface-bind.inria.fr/docs/Receptors/IG/P16871.html)

本地 GPU 小试已结束。生成 3 个骨架、6 条逆折叠序列。2 条通过几何门槛且来自同一个骨架，按家族选出 1 条。单链门槛通过，pLDDT 78.77，Cα RMSD 2.48 Å。完整复评种子 64 的两方向 `ipSAE` 均为 0，同批 7_1 的 `ipSAE_min` 为 0.7172。目标核心 RMSD 0.35 Å，binder 相对设计的位置偏离 30.05 Å，接触 Jaccard 为 0。按预登记规则停止，候选未进入留出。漂移后的结构接近 3DI3 已观察糖基化的 N49，受体 ND2 到 binder 最近距离为 3.83 Å。该试验支持优先提高替代面定位复现率，再扩大序列数。

`branch-summary.json` 保存批次结论与原始 PAE 校验。结果摘要、输入、评估和控制回归分别由 `EXPERIMENT-SHA256SUMS`、`CPU-SHA256SUMS` 与 `SUPPORT-SHA256SUMS` 校验。

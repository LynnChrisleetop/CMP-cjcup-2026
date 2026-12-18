# IL-7Rα SolubleMPNN 序列迭代

以 shared_face_03 的两个历史 OF3 构象为固定骨架进行 CPU SolubleMPNN 小试。保留靶点、binder 核心和三处优先保留的接触位点，去重得到 7 条新序列。AF2 两个单链模型的折叠门槛沿用最低 pLDDT ≥80 和最大 Cα RMSD ≤2.5 Å，共 7/7 条新序列通过。仅把折叠通过且最低 pLDDT 最高的变体与亲本推进到 AF2-Multimer，沿用原 535 行标准 MSA 和完整胞外域。

| 候选 | 最低 pLDDT | 最大 Cα RMSD Å | 通过 |
|---|---:|---:|---|
| shared_face_03 | 89.7 | 0.50 | True |
| OF3_seed42_01 | 90.0 | 0.49 | True |
| OF3_seed42_02 | 90.1 | 0.46 | True |
| OF3_seed42_03 | 90.0 | 0.72 | True |
| OF3_seed42_04 | 89.9 | 0.44 | True |
| OF3_seed43_01 | 89.6 | 0.52 | True |
| OF3_seed43_03 | 89.5 | 0.83 | True |
| OF3_seed43_04 | 90.0 | 0.55 | True |

| 候选 | 模型 | ipSAE10 | ipTM | 结合姿态 RMSD Å |
|---|---|---:|---:|---:|
| shared_face_03 | model_1 | 0.240 | 0.515 | 1.87 |
| shared_face_03 | model_3 | 0.151 | 0.451 | 4.42 |
| OF3_seed42_02 | model_1 | 0.456 | 0.632 | 20.33 |
| OF3_seed42_02 | model_3 | 0.224 | 0.492 | 17.83 |

本轮用于筛选候选，未取得官方评分。TL1A 草稿未提交。

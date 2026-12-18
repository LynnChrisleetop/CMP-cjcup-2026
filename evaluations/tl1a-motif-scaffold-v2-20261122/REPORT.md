# TL1A 共识接触锚定骨架重生成

对齐两条亲本的四个预测并解析三聚体链置换，固定两套共识界面片段。只重建其余 binder 骨架与序列。标准复评用完整 180 aa 三聚体、1024 行目标 MSA、默认 ESMFold2，种子 46 初筛，接近对照并保持锚点姿态和接触的进入种子 47。通过二次门槛后才显式复核 N133 与可开发性。所有分数均是本地代理。

同协议对照为 {'alt80_design_3_0': [0.542142, 0.569235], 'alt80_R60K': [0.555571, 0.579603]}。两张 L4 并行；没有可直接复用的运行中 A100，上一台 A100 使用了不同的模型适配路径，本轮保留已固定的原生模型。TL1A v04、IL-7Rα v03 及 7_1 保留，两个赛道未上传或提交。

## wide_anchor

生成 3 个骨架、6 条序列。送评 3 个骨架，每个 2 条。

| 候选 | ipSAE10 seed46 | seed47 | 锚点 RMSD Å | 锚点接触恢复率 |
|---|---:|---:|---:|---:|
| tl_motif_v2_wide_anchor_design_0_0 | 0.000 | — | 29.72 | 0.00 |
| tl_motif_v2_wide_anchor_design_0_1 | 0.000 | — | 32.70 | 0.12 |
| tl_motif_v2_wide_anchor_design_1_0 | 0.000 | — | 32.35 | 0.02 |
| tl_motif_v2_wide_anchor_design_1_1 | 0.000 | — | 35.43 | 0.06 |
| tl_motif_v2_wide_anchor_design_2_0 | 0.000 | — | 35.99 | 0.06 |
| tl_motif_v2_wide_anchor_design_2_1 | 0.000 | — | 20.96 | 0.00 |

第二种子与 N133、可开发性明细见 decisions.json。

## core_anchor

生成 3 个骨架、6 条序列。送评 3 个骨架，每个 2 条。

| 候选 | ipSAE10 seed46 | seed47 | 锚点 RMSD Å | 锚点接触恢复率 |
|---|---:|---:|---:|---:|
| tl_motif_v2_core_anchor_design_0_0 | 0.000 | — | 18.51 | 0.02 |
| tl_motif_v2_core_anchor_design_0_1 | 0.000 | — | 17.80 | 0.02 |
| tl_motif_v2_core_anchor_design_1_0 | 0.000 | — | 21.95 | 0.00 |
| tl_motif_v2_core_anchor_design_1_1 | 0.000 | — | 15.38 | 0.02 |
| tl_motif_v2_core_anchor_design_2_0 | 0.000 | — | 25.44 | 0.00 |
| tl_motif_v2_core_anchor_design_2_1 | 0.000 | — | 21.03 | 0.00 |

第二种子与 N133、可开发性明细见 decisions.json。

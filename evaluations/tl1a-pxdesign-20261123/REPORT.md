# TL1A 共识接触锚定骨架重生成

A100 上以种子 637540 在 TL1A 三聚体两个表面生成 4 个 80 aa 骨架，4 个通过骨架适配。适配时用三聚体链置换校正晶体与 ESMFold2 的链顺序，之后用 SolubleMPNN 配序列，ESMFold2 复评。通过骨架连通、序列和单链折叠三项筛查后才进入复合物复评。标准复评用完整 180 aa 三聚体、1024 行目标 MSA、默认 ESMFold2，种子 46 初筛，接近对照并保持锚点姿态和接触的进入种子 47。通过二次门槛后才显式复核 N133 与可开发性。所有分数均是本地代理。

远端 166/167 表面的入选骨架与 G53A 的靶点接触集合 Jaccard 为 0.000。第二个远端骨架只接触 3 个靶标残基，停在几何筛查。

同协议对照为 {'tl_i79t_contact_53A': {'46': 0.621888, '47': 0.633152}, 'tl_alt28_surface_79T': {'46': 0.602428, '47': 0.618452}}。复评沿用相同的原生权重和推理参数。TL1A v04、IL-7Rα v03 及 7_1 保留，两个赛道未上传或提交。

## px_independent

对 4 个骨架生成了 8 条序列。6 条进入单链筛查，6 条进入完整复合物复评，0 条通过首轮复合物门槛。

| 候选 | 单链 pLDDT | ipSAE10 seed46 | seed47 | 姿态 RMSD Å | 设计接触恢复率 |
|---|---:|---:|---:|---:|---:|
| tl_independent_px_independent_distal166_sample_0_0 | 80.9 | 0.000 | — | 54.69 | 0.00 |
| tl_independent_px_independent_distal166_sample_0_1 | 87.5 | 0.000 | — | 66.16 | 0.00 |
| tl_independent_px_independent_edge221_sample_0_0 | 84.5 | 0.014 | — | 25.63 | 0.06 |
| tl_independent_px_independent_edge221_sample_0_1 | 84.6 | 0.019 | — | 30.00 | 0.03 |
| tl_independent_px_independent_edge221_sample_1_0 | 81.5 | 0.000 | — | 2.20 | 0.50 |
| tl_independent_px_independent_edge221_sample_1_1 | 85.0 | 0.322 | — | 7.77 | 0.27 |

分级结果见 decisions.json，原始表位接触比较见 surface-audit.json。

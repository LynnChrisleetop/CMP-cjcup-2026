# 长江杯候选默认 ESMFold2 复评

IL-7Rα 独立草稿位于 submissions/IL7RA/20261122_v01，仅含 shared_face_03，80 aa，name,sequence，摘要 720 字符，通过本地校验。TL1A v03 草稿保留。两赛道均未上传或提交。

同一组固定默认种子 46、47（IL-7Rα 是已测试种子的复跑），各 1 样本、无模板、仅靶点 MSA，20 loops、200 步。IL-7Rα 使用 219 aa/535 行，TL1A 使用 180 aa ×3/1024 行。保留 TL1A 低分对照 v20_p74N 和 IL-7Rα 历史 design_1_1、interface_03，本批未重算它们。官方确切权重、种子及 ipSAE 口径未验证。完成 8/8。

| 赛道 | 候选 | ipSAE10（种子 46 / 47） | 最低值 |
|---|---|---:|---:|
| TL1A | d20_v12_02 | 0.000 / 0.000 | 0.000 |
| TL1A | d20_v12_07 | 0.000 / 0.000 | 0.000 |
| TL1A | alt80_design_3_0 | 0.542 / 0.569 | 0.542 |
| IL7RA | shared_face_03 | 0.012 / 0.148 | 0.012 |

C 端 His 标签复核采用 Asp239 Cα 附近几何距离。7 份结构距离 binder 为 50.65–62.67 Å，28 Å 的直接 His6 可及范围粗筛无命中；实际连接肽未知。重读 4 份 OF3 N182 NAG 二糖构象，复得 14.02–18.90 Å 的最近距离，所测构象未见严重跨链重叠。具体糖型、占据率和长糖链仍待确认。

新颖性结果：{"rows": [{"id": "shared_face_03", "pdb": {"best": {"identity": 0.46, "coverage": 0.9625, "target": "24wd_A"}, "high_similarity_alerts": []}, "swissprot": {"best": {"identity": 0.518, "coverage": 0.9875, "target": "Q869E1"}, "high_similarity_alerts": []}, "patent": {"best": null, "high_similarity_alerts": []}}], "scope": "Frozen local PDB, Swiss-Prot and archived IL7RA patent supplement (six publications). Frozen official database unavailable."}。该筛查覆盖本地冻结 PDB、Swiss-Prot 与 305 条 IL-7Rα 补充专利记录，官方数据库未获得。

亲本、原主备与替代表位均保留。结果以固定默认设置及既有 AF2/OF3 证据评估，特别比较低分尾部。选取的遮蔽图案独立归档，不用于排名。历史复评：runs/TL1A/esmfold2-alt80-review-20261121/REPORT.md 与 runs/IL7RA/shared-face03-seed-audit-20261122/REPORT.md。

默认复评优先级（赛道内按最低值再按中位数排序）见 priority.json。IL-7Rα 草稿为暂定主选，保留用于后续默认验证；TL1A 原草稿和对照保留。

补充迭代：7 条历史 SolubleMPNN 变体按各自同进程亲本的局部重排结果作对照，OF3_seed43_01 的界面能量变化 -3.81 REU、未满足位点减少 1，7 个局部相容糖链探针均未撞 binder。默认 ESMFold2 进度与分数：[(46, 0.056964), (47, 0.033547)]。该变体不在提交草稿中。

结论：TL1A 的 alt80 在默认 ESMFold2 的入围代理排序第一。两个新姿态较 seed42 相差 0.90–1.48 Å，界面 PAE 中位数 2.83–2.99 Å。保留 v12_02、v12_07 的 AF2/OF3 证据和全部草稿项。IL-7Rα 的 OF3_seed43_01 两个默认种子 ipSAE10 0.057 和 0.034，相对参考偏差约 22–23 Å，保留为未晋级候选。shared_face_03 保留在暂定草稿，默认筛选复现仍不足。

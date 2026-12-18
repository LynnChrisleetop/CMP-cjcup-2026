# IL-7Rα 亲本与 SolubleMPNN 变体复核

两条序列使用相同 219 aa 靶点及 535 行标准 MSA。AF2 复用上一轮标准 MSA 模型 1/3。ESMFold2 同为 seed44，使用默认遮蔽。OF3 对照取既有同协议的亲本结果，变体使用 4 个种子。表中姿态 RMSD 相对于各自溯源骨架，N182 是裸 Asn ND2 至 binder 最近重原子距离，糖链代理明细单列于 summary.json。

| 候选 | 模型 | ipSAE10 | 对溯源姿态 RMSD Å | N182 最近距离 Å |
|---|---|---:|---:|---:|
| shared_face_03 | AF2 model_1 | 0.240 | 1.87 | 17.92 |
| shared_face_03 | AF2 model_3 | 0.151 | 4.42 | 17.81 |
| shared_face_03 | ESMFold2 seed44 | 0.674 | 3.93 | 18.01 |
| OF3_seed42_02 | AF2 model_1 | 0.456 | 20.33 | 13.06 |
| OF3_seed42_02 | AF2 model_3 | 0.224 | 17.83 | 13.39 |
| OF3_seed42_02 | ESMFold2 seed44 | 0.013 | 12.98 | 10.91 |
| OF3_seed42_02 | OF3 seed42 | 0.048 | 5.99 | 18.35 |
| OF3_seed42_02 | OF3 seed43 | 0.063 | 5.43 | 18.25 |
| OF3_seed42_02 | OF3 seed44 | 0.020 | 11.78 | 18.84 |
| OF3_seed42_02 | OF3 seed45 | 0.030 | 8.55 | 18.99 |
| shared_face_03 | OF3 seed42（历史） | 0.253 | 1.66 | 17.15 |
| shared_face_03 | OF3 seed43（历史） | 0.353 | 1.78 | 17.30 |
| shared_face_03 | OF3 seed44（历史） | 0.225 | 1.87 | 17.26 |
| shared_face_03 | OF3 seed45（历史） | 0.213 | 2.17 | 17.29 |

变体两套 AF2 的姿态彼此 RMSD 3.18 Å，靶点表位 Jaccard 0.905。亲本两套 AF2 分别为 3.03 Å 和 0.842。下表直接对齐变体的 AF2 与 OF3，比较跨模型的姿态和表位。

| AF2 | OF3 | 姿态 RMSD Å | 表位 Jaccard |
|---|---|---:|---:|
| model_1 | seed42 | 24.59 | 0.571 |
| model_1 | seed43 | 24.63 | 0.545 |
| model_1 | seed44 | 29.15 | 0.571 |
| model_1 | seed45 | 26.84 | 0.667 |
| model_3 | seed42 | 22.00 | 0.522 |
| model_3 | seed43 | 22.15 | 0.500 |
| model_3 | seed44 | 26.71 | 0.522 |
| model_3 | seed45 | 24.29 | 0.609 |

另核对了已有 RFdiffusion3 产物。两个已生成骨架属于 TL1A，四条衍生序列在 V15 已完成 AF2/OF3 标准 MSA 验证，平均 ipSAE10 为 0–0.007。本轮没有再次使用同批骨架。

TL1A 草稿未提交。

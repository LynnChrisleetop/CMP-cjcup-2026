# TL1A 独立骨架小批设计

两臂去掉预设二级结构。anchored80 沿用较远的原热点，broad90 保留排除位点并去掉正热点。设计使用原归档的 2RE9 观测三聚体；对接复评使用完整 180 aa×3 和 1024 行标准靶点 MSA、默认 ESMFold2。每条先种子 46，ipSAE10≥0.50 且无严重跨链碰撞才跑 47。第二次同样 ≥0.50、两种子姿态 RMSD≤3 Å、接触 Jaccard≥0.60 后才做 N133 和可开发性检查。以上均为内部操作门槛。

同协议原对照 46/47：{'alt80_design_3_0': [0.542142, 0.569235], 'alt80_R60K': [0.555571, 0.579603]}。

## anchored80

独立骨架 4，不同序列 8，通过初筛 8 条，进入默认 ESMFold2 2 条。

[
  {
    "id": "tl_ind_anchored80_design_3_0",
    "seed46": 0.0
  },
  {
    "id": "tl_ind_anchored80_design_1_0",
    "seed46": 0.0
  }
]

## broad90

独立骨架 4，不同序列 8，通过初筛 2 条，进入默认 ESMFold2 1 条。

[
  {
    "id": "tl_ind_broad90_design_0_0",
    "seed46": 0.0
  }
]

两张现有 L4 运行；TL1A v04 与 IL-7Rα v03 均保留，7_1 不改，未上传或提交。

三条均未达第一阶段门槛，本轮没有触发第二种子、N133 或可开发性复核。拓扑检查及失败姿态见 backbone-diversity.json、failure-geometry.json。按目标序列映射和三聚体置换比较：
[
  {
    "id": "tl_ind_anchored80_design_3_0",
    "ipSAE10": 0.0,
    "binder_pLDDT": 75.98616027832031,
    "binder_fold_RMSD_A": 0.6664574422326246,
    "design_pose_RMSD_A": 66.870160236818,
    "target_aligned_positions": 164
  },
  {
    "id": "tl_ind_anchored80_design_1_0",
    "ipSAE10": 0.0,
    "binder_pLDDT": 76.31288146972656,
    "binder_fold_RMSD_A": 0.8319416265645213,
    "design_pose_RMSD_A": 64.37422642493644,
    "target_aligned_positions": 164
  },
  {
    "id": "tl_ind_broad90_design_0_0",
    "ipSAE10": 0.0,
    "binder_pLDDT": 76.61412811279297,
    "binder_fold_RMSD_A": 0.635691964656818,
    "design_pose_RMSD_A": 39.313582050921234,
    "target_aligned_positions": 164
  }
]

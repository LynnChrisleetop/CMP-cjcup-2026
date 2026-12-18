# 双突变与短骨架复评

TL1A 双突变在相同种子下与 alt80 亲本比较，保留原草稿。

{
  "parent_properties": {
    "GRAVY": -0.7125000000000002,
    "instability_proxy": 62.730124999999994,
    "charge_7_4": -3.337648378150604,
    "cys": 0
  },
  "rows": [
    {
      "id": "alt80_R60K_L78N",
      "properties": {
        "GRAVY": -0.7962500000000002,
        "instability_proxy": 63.67262499999999,
        "charge_7_4": -3.3401288525845167,
        "cys": 0
      },
      "results": [
        {
          "seed": 46,
          "ipSAE10": 0.557734,
          "parent_ipSAE10": 0.542142,
          "pose_A": 0.10494502373245593,
          "jaccard": 0.9672131147540983,
          "contact_PAE": 2.854015827178955,
          "hard_overlap": 0,
          "glycan_clear": true,
          "glycan_min_A": 7.507907339799153
        },
        {
          "seed": 47,
          "ipSAE10": 0.593919,
          "parent_ipSAE10": 0.569235,
          "pose_A": 0.316776666708001,
          "jaccard": 0.9642857142857143,
          "contact_PAE": 2.5263419151306152,
          "hard_overlap": 0,
          "glycan_clear": true,
          "glycan_min_A": 7.14870352810604
        }
      ]
    }
  ]
}

IL-7Rα 独立骨架生成记录 16 条，初筛通过 10 条。

[
  {
    "track": "TL1A",
    "id": "alt80_R60K_L78N",
    "seed": 46,
    "ipSAE10": 0.557734
  },
  {
    "track": "TL1A",
    "id": "alt80_R60K_L78N",
    "seed": 47,
    "ipSAE10": 0.593919
  },
  {
    "track": "IL7RA",
    "id": "il7_short_design_2_1",
    "seed": 46,
    "ipSAE10": 0.0
  },
  {
    "track": "IL7RA",
    "id": "il7_short_design_3_1",
    "seed": 46,
    "ipSAE10": 0.011929
  },
  {
    "track": "IL7RA",
    "id": "il7_short_design_4_1",
    "seed": 46,
    "ipSAE10": 0.0
  },
  {
    "track": "IL7RA",
    "id": "il7_short_design_5_1",
    "seed": 46,
    "ipSAE10": 0.208168
  },
  {
    "track": "IL7RA",
    "id": "il7_short_design_5_1",
    "seed": 47,
    "ipSAE10": 0.0
  }
]

两个赛道均未上传或提交。

## 决定
TL1A 双突变在 ESMFold2 两种子均提高 ipSAE10 并维持亲本姿态，N133 两个代表构象无严重跨链碰撞。本地新颖性无高相似警报。AF2 独立复核出现转向和界面分数分歧（模型 1 姿态差 20.70 Å，模型 3 ipSAE10 0.019 对亲本 0.583），固定骨架局部界面能量也变差，保留为研究备选。IL-7Rα 短骨架首筛仅 5_1 达 0.208，相对设计偏离 62.14 Å，次种子为 0，未晋级。两赛道原草稿保留，本轮使用两张 L4。

# IL-7Ra 受体在场设计输入（2026-11-28）

从 `raw/2026-11-03/3DI3-assembly1.cif` 直接派生，保留晶体 auth 编号，附官方编号映射。

## 为什么重建

历史唯一设计输入 `prepared/2026-11-11/design_input/3DI3_chain_B.observed.pdb` 只有 D1 单体、
无糖链、无结合伙伴。IL-7Ra 在完整受体上偏移 59/63 A 与该输入的构成互为因果。

## 本目录内容

| 文件 | 说明 |
|---|---|
| `IL7RA_receptor_only.pdb` | B 链受体 + 已解析 NAG（C/D/E），**不含**伙伴链 |
| `IL7RA_receptor_with_partner.pdb` | B 链受体 + 晶体伙伴 A 链 + NAG，用于评估伙伴占据的表位 |
| `residue_map.tsv` | 晶体 auth 编号 -> 官方编号 |
| `GLYCAN_SEQUON_AUDIT.tsv` | 官方序列上全部 N-X-S/T sequon 与实际解析糖的对照 |
| `manifest.json` | 来源文件 sha256、偏移、连接几何、变体清单 |

## 编号

`official_position = 链 B 内序号 + 37`（1-based）。由比对确定，唯一的错配是
crystal auth 46 的 T 对 official 66 的 I，即文档记载的 I66T。

晶体 B 链覆盖官方 37-229。

## 糖链（由共价几何判定，本文件无 _struct_conn）

| 受体残基（官方编号） | 糖链 | NAG C1–ND2 距离 |
|---|---|---|
| N151 | C（1 号起） | 1.45 Å |
| N65 | D（1 号起） | 1.457 Å |
| N49 | E（1 号起） | 1.45 Å |

**N182 在这套坐标里没有解析糖。** 它是表面 ASN，任何关于 N182 糖链空间的陈述都属建模情景，
不是观测。此前从未记录的 N49、N65 反而带解析糖链，且位于受体表面。

## 未解决

项目内部评分口径写作 `Glu21-Asp239`，但 `official_human.fasta` 只有 236 个残基
（编号 1-236）。239 超出该序列末端，说明评分口径与竞赛官方序列用的是**两套不同编号**。
在核实之前，任何"完整受体"表述必须指明所用编号体系。

# 记录字段

这些表是内部索引。提交 CSV 只用官网模板里的列，表头以登录后拿到的模板为准，不在这里虚构。

单位写在本文件里。置信度要标明 0–1 还是 0–100；距离用 Å；实测 KD 保留原始单位，并另设换算列。耗时分开写秒、墙钟小时和 GPU 小时。缺失用 `NA` 或空值，不用 0。

## `registry/candidates.tsv`

一条候选一行。`sequence` 是拟提交的成熟蛋白序列。

| 字段 | 含义 |
|---|---|
| `candidate_id` | 永久 ID，不含当前排名 |
| `target_id` | 如 `TL1A`、`IL7RA` |
| `molecule_type` | `minibinder` 或 `VHH` |
| `sequence` | 大写标准氨基酸序列 |
| `length_aa` | 序列长度 |
| `sequence_sha256` | 归一化序列的 SHA-256 |
| `first_generated_at` | 首次生成时间，含时区 |
| `origin_run_id` | 首次出现的运行 |
| `parent_candidate_id` | 有父设计时填写；从头生成留空 |
| `target_manifest_sha256` | 当时使用的靶点 manifest |
| `generation_method` | 实际工具名称 |
| `generation_config_sha256` | 实际配置哈希 |
| `status` | 如 `generated`、`rejected`、`shortlisted`、`submitted` |
| `rejection_reason` | 淘汰原因；未淘汰留空 |

## `registry/provenance.jsonl`

同一序列的多来源和父子关系，每行一个 JSON 对象。精确序列相同则合并为同一 `candidate_id`，但每条来源都保留。

建议字段：`candidate_id`、`sequence_sha256`、`run_id`、`source_path`、`parent_candidate_id`、`recorded_at`。

## `registry/evaluations.tsv`

评估索引。原始分数放在 `evaluations/<靶点>/<evaluation_id>/`，不把缺失分数填进索引冒充低分。

| 字段 | 含义 |
|---|---|
| `evaluation_id` | 一次评估 |
| `candidate_id` | 对应候选 |
| `sequence_sha256` | 被评估的序列 |
| `target_id` | 靶点 |
| `target_manifest_sha256` | 靶点版本 |
| `evaluator_name` | 工具名 |
| `evaluator_version` | commit、release 或权重标识 |
| `evaluation_role` | `official_aligned`、`proxy_evaluation` 或 `robustness` |
| `evaluation_config_sha256` | 评估配置 |
| `seed` | 随机种子；未知写 `NA` |
| `status` | `ok`、`error`、`incomplete` |
| `started_at` | 开始时间 |
| `finished_at` | 结束时间 |
| `summary_path` | 相对项目根的摘要路径 |
| `notes` | 错误、链映射或未确认假设 |

一次评估绑定 `candidate_id + sequence_sha256 + target_manifest_sha256 + evaluator_version + evaluation_config_sha256 + seed`。

## 运行清单

每个 `runs/<靶点>/<run_id>/run_manifest.json` 至少包含：工具名称、源码 commit 或 release、权重标识及校验值、环境、完整命令、实际配置及哈希、输入文件及哈希、随机种子、GPU 型号及显存、开始与结束时间、墙钟耗时、GPU 小时、退出码、输出路径、运行状态和失败原因。

## 算力、漏斗与小试

`reports/compute_usage.tsv`：按 GPU 型号记账。

`reports/funnel.tsv`：某一运行在某一筛选层留下的数量和淘汰原因。

`reports/pilot_comparison.tsv`：小试比较。不同靶点的原始分数不能当成同一把难度尺。内部效率只作 `通过同一套内部复核的不同家族数 / 实际 GPU 小时`，它不是实验命中率。

## 靶点 manifest

`targets/<靶点>/target_manifest.json` 在资料准备完成时创建。需要回答手册第 4.1 节的 8 个问题：官方区间、序列核对、链与残基对应、缺失坐标与工程突变、装配选择、糖链与遮挡、实验构建中尚未确认的部分、每一步准备的输入输出和哈希。

残基映射表 `residue_map.tsv` 的列：

```text
target_id
uniprot_accession
uniprot_position
uniprot_residue
source_structure_id
source_entity_id
source_chain_id
source_residue_number
source_insertion_code
source_residue
prepared_chain_id
prepared_residue_number
prepared_residue
coordinate_status
modification_or_mutation
notes
```

`coordinate_status` 只用 `experimental`、`missing`、`modeled`。补全坐标不是新的实验结构。

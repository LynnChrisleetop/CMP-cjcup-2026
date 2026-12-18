# 长江杯 2026 AI 蛋白质设计挑战赛

<!-- cpu-target-preparation-2026-11-03 -->
**2026-11-03 最新进展：CPU靶点输入准备已完成。** 官方范围序列、原始结构/装配、残基映射、标签/差异/糖链审查及验收记录已入库；尚未生成参赛候选。

[打开靶点输入说明与待办](docs/靶点输入准备与待办_2026-11-03.md)。旧准备盘点和早期状态文字请结合记录时间理解。


项目根目录：`DPcompetition/changjiang-cup-2026/`。路径使用相对位置，不写死盘符或用户名。

当前执行手册是 [`docs/handbook/长江杯2026_AI蛋白质设计挑战赛_参赛执行手册.md`](docs/handbook/长江杯2026_AI蛋白质设计挑战赛_参赛执行手册.md)（v1.1）。按日任务见 [`docs/schedule.md`](docs/schedule.md)。改规则、排期或策略时，同时更新手册首页版本和 [`docs/decisions.md`](docs/decisions.md)。

## 当前状态

| 项 | 内容 |
|---|---|
| 阶段 | S0 目录已完成。11-03 报名、发信、确认算力并开始下载靶点 |
| 截止日期 | 2026-11-30 23:59:59；时区待官方确认。内部目标是 11 月 28–29 日提交 |
| 详细排期 | [`docs/schedule.md`](docs/schedule.md) |
| 暂定主攻 | TL1A minibinder |
| 同步小试 | IL-7Rα minibinder |
| 暂不投入 | VHH 赛道、GLP-1R；不从头训练基础模型 |
| 主生成工具 | BindCraft。镜像先试 `registry.dp.tech/davinci/bindcraft:20251220175754`，尚未在本项目跑通 |
| GPU | Trisol，pygmalion / w1，每次 1 张 `NVIDIA A100-SXM4-80GB`。见 D-20261110-01 |
| 下一次复查 | 双靶点小试结束后，写入 `docs/decisions.md` |

计算分数不是实测 KD，也不能当成名次。

## 目录

| 路径 | 放什么 |
|---|---|
| `docs/handbook/` | 当前执行手册 |
| `docs/schedule.md` | 从 11-03 到提交日的任务、产物和停止条件 |
| `docs/rules/` | 官网规则、公告、赛题的原文快照和读取日期 |
| `docs/decisions.md` | 赛道、工具、筛选策略的变更及理由 |
| `docs/questions-to-organizer.md` | 向组委会确认的问题与答复原文 |
| `docs/methods-draft.md` | 方法摘要草稿，只写已经做过的步骤 |
| `docs/glossary.md` | 术语和指标含义 |
| `targets/<靶点>/raw/` | 未修改的 UniProt、PDB、mmCIF |
| `targets/<靶点>/prepared/` | 清理、裁剪、补全后的派生输入 |
| `references/literature/` | 靶点与方法文献索引 |
| `references/novelty_db/` | 新颖性比对库的来源、版本、校验值 |
| `configs/` | 环境、生成、评估配置模板 |
| `vendor/` | 外部工具的锁定版本，默认不纳入版本管理 |
| `runs/<靶点>/<run_id>/` | 一次生成任务的配置、日志和原始输出 |
| `registry/` | 候选、来源、评估的总索引 |
| `evaluations/<靶点>/<evaluation_id>/` | 一次评估的结构、原始分数和摘要 |
| `selections/<靶点>/<版本>/` | 候选组合、聚类和选择理由 |
| `submissions/<靶点>/<版本>/` | 冻结的提交包、哈希和回执 |
| `official_results/` | 组委会原始结果（只读）和派生分析 |
| `reports/daily/` | 每日一页状态 |
| `reports/*.tsv` | 算力、小试比较、筛选漏斗 |
| `tools/` | 辅助脚本。目前只有规划，尚未实现 |

`runs/`、`evaluations/`、`selections/`、`submissions/` 在对应赛道真正开始后再按运行建立子目录。不要预先放入假序列、假分数或假回执。

## 四种 ID

| 标识 | 示例 | 含义 |
|---|---|---|
| `run_id` | `TL1A_20261105T090000+0800_BC01` | 一次生成任务 |
| `candidate_id` | `TL1A_R20261105A_C000123` | 一条候选的永久身份 |
| `evaluation_id` | `TL1A_E20261106A_000123` | 某候选在固定条件下的一次评估 |
| `submission_version` | `20261128_v01` | 一次冻结的提交包 |

精确相同的序列按 `sequence_sha256` 合并身份，并保留全部生成来源。序列发生变化时新建候选，并填写父候选 ID。

## 下一步

11-03 按 [`docs/schedule.md`](docs/schedule.md) 做四件事：报名、发送 P0/P1、保存官网原文、填算力边界，并开始下载 TL1A 和 IL-7Rα。问题原文在 [`docs/questions-to-organizer.md`](docs/questions-to-organizer.md)，字段定义在 [`registry/schema.md`](registry/schema.md)。

<!-- readiness-audit-2026-11-03 -->
## 2026-11-03 实际准备状态盘点

[本项目当前准备状态与下一步](docs/靶点输入准备与待办_2026-11-03.md) · [准备前文件清单快照](reports/readiness_2026-11-03_files.md)。盘点基于实际产物；旧文档中的状态文字需结合记录日期理解。

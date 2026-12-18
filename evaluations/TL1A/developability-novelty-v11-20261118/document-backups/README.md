# 长江杯 2026 AI 蛋白质设计挑战赛

> Recycle 2 对照已结束：两条初稿最终置信度提高、跨链 CA 碰撞归零，但均未通过最终筛选，候选仍为 0。36 个文件已回收并校验。见 [受控复跑结果](docs/受控复跑结果_2026-11-17.md)。

> 已完成失败结构审查，未发现错链或输入碰撞；固定原种子，以 recycle 1→2 做受控 A100 复跑。见 [审查与复跑说明](docs/失败结构审查与受控复跑_2026-11-17.md)。

> 最新结果：A100 两次小试已结束，2 个结构初稿均被淘汰，合格候选为 0；34 个产物文件已回收并校验。见 [A100 小试结果](docs/A100小试结果_2026-11-17.md)。

> L4 已通过基础 GPU 验收，但完整小试实测 OOM；已提交有界 A100 续跑。见 [验收与续跑记录](docs/L4验收与A100续跑_2026-11-17.md)。

> 2026-11-17：已在 EnzymeDesign 续接共享目录；输入复核通过，找到已通过 CPU 预检的完整环境，尚无候选。最新状态见 [共享目录续接检查](docs/共享目录续接_2026-11-17.md)。

<!-- cpu-target-preparation-2026-11-03 -->
**2026-11-03 历史记录：CPU靶点输入准备已完成。** 官方范围序列、原始结构/装配、残基映射、标签/差异/糖链审查及验收记录已入库；尚未生成参赛候选。

[打开靶点输入说明与待办](docs/靶点输入准备与待办_2026-11-03.md)。旧准备盘点和早期状态文字请结合记录时间理解。


项目根目录：`DPcompetition/changjiang-cup-2026/`。路径使用相对位置，不写死盘符或用户名。

当前执行手册是 [`docs/handbook/长江杯2026_AI蛋白质设计挑战赛_参赛执行手册.md`](docs/handbook/长江杯2026_AI蛋白质设计挑战赛_参赛执行手册.md)（v1.1）。按日任务见 [`docs/schedule.md`](docs/schedule.md)。改规则、排期或策略时，同时更新手册首页版本和 [`docs/decisions.md`](docs/decisions.md)。

## 当前状态

| 项 | 内容 |
|---|---|
| 阶段 | CPU 输入复核通过；11-10 GPU 小试因依赖缺失失败，尚无候选。最新记录见 docs/CPU准备进展_2026-11-11.md |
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
| `tools/` | 输入校验、序列基础筛查、环境预检、小试打包及复现脚本；见 tools/README.md |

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

以 [CPU 准备进展](docs/CPU准备进展_2026-11-11.md) 为当前状态入口；先完成运行环境准备和 GPU 验收，再生成候选。


历史计划（11-03）：按 [`docs/schedule.md`](docs/schedule.md) 做四件事：报名、发送 P0/P1、保存官网原文、填算力边界，并开始下载 TL1A 和 IL-7Rα。问题原文在 [`docs/questions-to-organizer.md`](docs/questions-to-organizer.md)，字段定义在 [`registry/schema.md`](registry/schema.md)。

<!-- readiness-audit-2026-11-03 -->
## 2026-11-03 实际准备状态盘点

[本项目当前准备状态与下一步](docs/靶点输入准备与待办_2026-11-03.md) · [准备前文件清单快照](reports/readiness_2026-11-03_files.md)。盘点基于实际产物；旧文档中的状态文字需结合记录日期理解。

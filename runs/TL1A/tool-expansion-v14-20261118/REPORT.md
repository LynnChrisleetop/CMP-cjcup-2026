# V14 工具接入与验证报告

保留 d20_v12_02 主选、d20_v12_07 备选及历史对照。本报告区分运行验收与候选有效性；结构预测不能替代实验结合验证。

## 已找到并接入的工具

- Mol-1：复用 qlw/Nuclease-bench/mol1_20261118；原库与原核酸酶 benchmark 不修改。通过任务内适配器导出完整 PAE，实测三个 TL1A 四链复合物。
- ESMFold2：已拉取 macroversus/ESMFold2。采用完整 MSA 模型、上游 EsmFold2HFAdapter 适配多链输入，并保存原生坐标、PAE、链映射。Fast 版本不替代本轮目标 MSA 验证。
- RFdiffusionMPNN_APP：已拉取内部仓库；其设计核心为 Foundry/RFdiffusion3。实际运行采用固定版本官方 Foundry，避免 UI 评分被误当成结合验证。
- SolubleMPNN：之前 V8–V13 已使用；另拉取官方 ProteinMPNN 及 soluble 权重，CPU CLI 小试生成两条 80 aa 序列，ABC 靶标固定、仅设计 D。
- RFdiffusion v1：官方源码已拉取并记录版本；本轮未安装其独立旧环境，也未宣称其推理验收通过。

## 验证输入与限制

三条统一对照：d20_v12_02、d20_v12_07、alt80_design_3_0。靶标 180 aa × 3，binder 80 aa；标准目标 A3M 1024 条，binder query-only，无模板。目标 MSA SHA256：5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0。
PAE 与 CA/残基索引、链序列、pLDDT 尺度逐项检查通过后才运行冻结的 ipSAE 脚本。报告取 binder 与三个靶标副本的最大成对 ipSAE；整体 ipTM 可能被靶标三聚体主导，不代表 binder 界面成功。
新引擎仅一个随机种子；AF2/OF3 历史结果是多模型/多种子结果，不能将本表当作准确率排名或严格速度基准。ESMFold2 小试与加强复核均为明确指定参数，不宣称与赛事/平台未来配置完全等同。

| 引擎 / 协议 | 候选 | binder pLDDT | ipSAE10 | ipSAE15 |
|---|---|---:|---:|---:|
| Mol-1 / 20 cycles/200 steps, seed42, L4 | d20_v12_02 | 71.79 | 0.0176 | 0.1444 |
| Mol-1 / 20 cycles/200 steps, seed42, L4 | d20_v12_07 | 74.65 | 0.0187 | 0.1483 |
| Mol-1 / 20 cycles/200 steps, seed42, L4 | alt80_design_3_0 | 78.96 | 0.0107 | 0.0587 |
| ESMFold2 / 3 loops/50 steps, seed42, A100 | d20_v12_02 | 74.87 | 0.0106 | 0.0166 |
| ESMFold2 / 3 loops/50 steps, seed42, A100 | d20_v12_07 | 73.80 | 0.0000 | 0.0000 |
| ESMFold2 / 3 loops/50 steps, seed42, A100 | alt80_design_3_0 | 88.69 | 0.5552 | 0.5399 |
| ESMFold2 / 20 loops/200 steps, seed42, A100 | d20_v12_02 | 74.62 | 0.0000 | 0.0052 |
| ESMFold2 / 20 loops/200 steps, seed42, A100 | d20_v12_07 | 75.19 | 0.0000 | 0.0052 |
| ESMFold2 / 20 loops/200 steps, seed42, A100 | alt80_design_3_0 | 88.79 | 0.5709 | 0.5587 |

## 修复与可复现性

- Mol-1 默认包装器不导出详细置信度，已在本轮包装器打开导出；原 benchmark 未改。
- ESMFold2 原始 HF forward 是 trunk-only，改为包内官方 HFAdapter，输入与原生置信度映射检查通过。
- A100 避免安装器隐式升级 CUDA 13，固定 torch 2.11.0+cu128、esm 3.4.3、transformers 5.21.0。
- RFdiffusion3 固定 AtomWorks 3.0.1 / Biotite 1.6.0，匹配其 covalent-modification 构造接口；3.0.4 和 3.1.0 的不兼容尝试日志保留。
- 初次 RFdiffusion3 下载残缺且旧哈希只反映残片，已明确标记无效。完整权重通过固定公共镜像取得，验证 2690316669 字节、SHA256、全 ZIP CRC，并与官方源首尾各 65536 字节核对；不声称官方发布了完整哈希。
- 源码 commit、运行命令、输入、日志、原始输出、失败记录均保留。本轮未覆盖历史轮次。

## 推荐使用方式

优先把 RFdiffusion3 用于独立骨架/表位拓展，接 SolubleMPNN 和结构/序列初筛，再用标准目标 MSA 的 AF2/OF3 验证；ESMFold2/Mol-1 用于重点候选的跨模型复核。不要把所有模型串到每条初始序列上，也不要把更多模型的高低分直接平均为结合能力。

## 来源

- https://github.com/molence/Mol-1
- https://github.com/dauparas/ProteinMPNN
- https://github.com/RosettaCommons/foundry
- https://github.com/RosettaCommons/RFdiffusion
- https://github.com/Biohub/esm
- 内部源码：macroversus/ESMFold2、macroversus/RFdiffusionMPNN_APP、macroversus/Mol-1
- 权重镜像为 LevinHarness/rfdiffusion3-assets，revision d67069556d40548f83fae78a7b2ef1ca096435d6；非官方镜像，来源与验证范围见权重记录。

## 本轮结论与下一步优先级

1. RFdiffusion3 两条 80 aa 骨架均完成生成和初步几何检查，靶标 CA RMSD 约 0.06–0.09 Å；未见小于 1.8 Å 的跨链骨架原子对。旧表位骨架最小骨架原子距离 1.92 Å，仍需严格全原子复核，不能视为无碰撞定论。
2. 两条都是以 β 折叠为主的新骨架，分别含 40、43 个 pydssp β 残基，与当前三螺旋主选不同。新表位骨架的 5 Å 接触位点为 TL1A UniProt 163–170，在此生成姿态与主选 OF3 seed42 参考姿态之间无重叠。它不是实验表位结论，重新折叠后必须重新核对。
3. 两条骨架各生成两条互不重复的 80 aa SolubleMPNN 序列，共四条。序列、来源结构和标准目标 MSA 清单位于 next-validation/。它们尚未经过 AF2/OF3、可开发性及新颖性筛选，未晋升为合格候选。
4. ESMFold2 加强复核（20 loops/200 steps）中，alt80_design_3_0 的 ipSAE10 为 0.570865，binder pLDDT 88.79；与短参数的 0.555169 接近。两条主备选的 ipSAE10 都为 0。这只是同一种子不同强度的复核，不是独立多种子统计。
5. Mol-1 三条候选 ipSAE10 均低（0.0107–0.0187），与 AF2/OF3 及 ESMFold2 的支持度存在分歧。主备选继续保留为对照，不因一个模型换位，也不把旧高分当作已验证命中。应增加有实验依据的正对照和多种子复核，优先验证新表位 β 骨架与 alt80_design_3_0。
6. 已证明的收益是新的骨架/表位探索路线和更多独立复核信息；尚未证明命中率或实验结合性能提高。

## 归档验收

A100 作业：2123084397237252096；checkpoint：2123104843005440000。已取回并通过 SHA256/长度校验的文件：186，总字节：2754959652；COMPLETE 标记存在。完整权重已接入共享工具目录，残缺下载保留在 invalid-downloads/ 并明确标记无效。

A100 平台最终状态：succeeded；本轮计算任务已结束，无继续运行的小试。

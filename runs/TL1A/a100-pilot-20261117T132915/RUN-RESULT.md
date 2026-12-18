# A100 TL1A 有界小试结果（2026-11-17）

任务：2122562698104283136。小试已结束，完整产物已回收到本共享目录 artifacts/。

- 实际尝试 2 条：TL1A_l82_s513007, TL1A_l72_s987751。
- 两条初始阶段选中结构的 pLDDT 分别为 0.47, 0.58（工具 0–1 量纲）；均未通过初始阶段门槛，且记录严重碰撞。
- 保存 2 个被淘汰的 PDB，均在 artifacts/design/Trajectory/Clashing/；它们不是合格候选或提交包。
- trajectory_stats.csv、mpnn_design_stats.csv、final_design_stats.csv 均只有表头，0 个数据行；没有 MPNN FASTA。
- 触发两次尝试硬上限，设计内部计时 43 分 6 秒，设计退出码 0，未触及 2 小时时限。上游末尾“3 trajectories”是计数偏差，不能当成实际尝试数。
- GPU 采样峰值 37407 MiB，平均采样利用率 94.17%；为设备采样值，不保证覆盖瞬时峰值。
- 完整归档 34 文件、1,748,201 字节，与平台文件数和大小一致；本地 SHA256 清单再次检查通过。平台归档 ID 2122577010956972032。
- 平台标记 failed / exit code 1，但底层 Pod 为 Succeeded，设计日志和 exit_code.txt 为 0；外层状态不一致原因尚未确定，不能把平台成功与内部成功混用。
- 最后查询的平台费用为 ¥12.30，最终以账单为准。

证据：artifact-audit.json、result-summary.json、artifacts-SHA256SUMS、platform-terminal.log、platform-status-after-rescan.json、artifacts/design/failure_csv.csv。

回收脚本曾因请求 10000 行历史日志超过平台 5000 行限制而中断，已修复为 5000 并成功完成回收；原脚本和失败日志保留。此问题不影响已结束的设计计算。

本次只监控既有小试、归档和核验，未追加设计任务、未放宽过滤条件、未写入伪候选。下一步应先复核失败结构与现有设计假设，再决定是否开展新小试。

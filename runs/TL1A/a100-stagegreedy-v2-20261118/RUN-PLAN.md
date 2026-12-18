# 2026-11-18：72 aa 阶段保留与贪心优化

## 已有工具检查
- OpenFold3/OpenBind：qlw/openfold3/.venv/bin/of3 可运行；当前健康检查模型已加载、GPU 可用。已实际完成旧 72 aa 的三聚体+binder 四链预测，job fb524f59e202。
- LigandMPNN：qlw/LigandMPNN 下有模型权重与 .pixi 环境；PyTorch 2.5.1、CUDA 可用。可以在较可信骨架出现后用来补充序列设计，本轮仍优先复用 BindCraft 内置 MPNN。
- AlphaFold3：有代码、脚本与数据库目录，但本机没有脚本默认 alphafold3:latest 镜像；本轮不安装、不拉取。

## 实施与测试
正式安装目录没有修改。隔离 bundle:
reports/bundles/TL1A_stagegreedy_v2_20261118
1. 每个 logits/soft/hard 阶段分别保留最低 loss 与最高 binder pLDDT 的 aux 结构、对应 logits、离散 FASTA 和指标。
2. 这些是结构/序列快照，不是可精确恢复优化器的训练检查点；连续表示分数不等于离散序列分数。
3. 进入贪心时对快照序列去重，使用固定前两个 design_models、dropout=false、hard=true、soft=false 重新评估。所有候选采用相同条件，清除与旧单模型 loss 不可比的 best。
4. 最低 loss 离散序列作为起点，每轮比较父序列与4个突变。平分保留父序列；NaN/Inf 突变不接受；父序列非有限值时明确失败。
5. 最多30轮，连续10轮未改善停止。目标、热点、recycle2、质量过滤阈值不变。
6. ensemble PDB 和每模型 PDB 分别保存；下游 BindCraft 单模型碰撞检测只读取第一模型，避免混合模型产生假碰撞。贪心评分和置信度仍是两模型平均；最终是否有效须继续复预测/界面筛选。
7. 3项 CPU 回归测试通过：选择边界情况、阶段保存与不改变随机状态/父序列保留、单模型导出不修改原 ensemble。真实安装 ColabDesign 导入通过；源码入口/helper SHA 锁定，bundle SHA 验证通过。GPU 全流程仍待本轮验证。

## 本轮运行
- job: 2122735210737971200
- name: cjcup-tl1a-stagegreedy-v2-1118
- 1× A100-SXM4-80GB，pygmalion/w1，平台 settle_type=monthly。
- 固定72 aa、seed987751，1条轨迹，用于与前轮定位比较。
- 设计保护上限6小时；每轮按是否改善判断，不使用短小试时限。
- 目录：runs/TL1A/a100-stagegreedy-v2-20261118
- 首次提交2122734686026346496在准备阶段主动取消：发现多模型PDB与下游碰撞检测不兼容，修正后才提交v2。不得将取消任务计为科学失败样本。
- watch-and-recover.py 已后台启动。运行结束后获取平台日志、归档checkpoint并下载到本目录 artifacts，检查文件数量/字节数并记录SHA256。
- 运行时产物先在Trisol output；本机共享目录并不直接挂载进Trisol。最终回收完成前不能声称完整产物已在共享目录。

## 旧72 aa OpenFold3交叉复核
reports/optimization-audit-20261118/openfold3-baseline72
- 完整CIF、原子pLDDT、token PAE、mapping和summary已下载到共享目录并记录SHA256。
- 全部链显式 single_sequence，无目标MSA；仅1seed/1sample。
- CA平均pLDDT：target A35.28/B35.11/C34.42；binder D75.40。
- target-binder chain_pair_ipTM约0.050–0.054；不能视为可信结合界面。
- 由于目标本身折叠置信度低，不能凭此否定binder；这只是匹配条件的低信息量基线。后续应补充目标MSA后再交叉复核，而不是仅提高binder pLDDT。

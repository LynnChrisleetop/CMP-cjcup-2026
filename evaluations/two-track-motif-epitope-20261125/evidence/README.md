# 双赛道存档及提交草稿证据复核

## 存档

从项目根目录读取旧 runs、evaluations 与登记表。258 个本地结果包通过完整靶链与顺序、靶点序列哈希、标准 MSA 约定、结构与有限值 PAE 检查，覆盖 TL1A 的 84 条和 IL‑7Rα 的 34 条不同序列。登记表 224 行对应 221 个赛道与序列哈希组合。148 行评测登记和 120 行旧评分审计引用均找到对应文件。源清单记录 801 个文件哈希。历史实际扩散步数区分结果直接记载与根据已知运行设置推定两类。

- `archive-bundles.tsv` 逐结果记录输入、种子、机型、运行设置、各方向分数、接触的跨链 PAE 和对齐候选。
- `archive-candidate-groups.tsv` 汇总序列、结构与靶点接触面三种完整链接聚类，共 153、41、41 组。序列组阈值是 90% identity 和双向 80% coverage。结构组使用 binder 的 CE 对齐，要求双向至少 80% 覆盖和 RMSD 不超过 2 Å。靶点接触面组计算通过核心拟合检查的映射下的接触 Jaccard，阈值为 0.60，接触以 Cα 距离小于 8 Å 定义。
- `archive-pairwise.tsv` 保留逐对相似度，`archive-unregistered-id.tsv` 追踪无结果登记链接的历史条目，并显示已知候选别名。
- `archive-source-SHA256SUMS` 从项目根目录校验。这个分支的交付清单 `SHA256SUMS` 从本目录校验。

## 队列与草稿证据

- TL1A 历史复核建议来自同模型档的两条候选。tl_g53a_r31q 的历史种子 46、47、51 的本地最佳链对 ipSAE_min 为 0.538、0.501、0.514。tl_i79t_contact_53A 的历史种子 46、47、50 的同指标为 0.525、0.496、0.568。后者与 fixed_2 的种子 55 配对差为 −0.079。两条均通过本地重复检查，晋级状态由本轮配对留出结果和性质复核另行决定。
- IL‑7Rα 的 il7_long_design_3_1 在种子 55 两个方向均无小于 10 Å 的跨链 PAE，最小值分别为 15.54 Å 与 15.32 Å，和种子 54 的姿态偏移约 23.79 Å，保留为条件备选。四个已确认的 IL‑7Rα 候选存在两个代表性 binder 折叠组，但复用同一靶点接触面。
- `draft-evidence-check.json` 核对 v07 的 4 条与 v08 的 8 条、序列格式与哈希、重复、归档对照库和离线预检。组委会的新颖性判定仍待确认。这两份草稿均保留为本地草稿。
- `selector-coverage.json` 记录 61 个预筛行、17 个种子级标签与 11 个有标签的不同候选。标签来自既有选择性送评，跨骨架和跨靶点的有效训练覆盖有限。本轮记录可前置计算的特征，训练等补齐随机或分层送评后再检验。

## 补充分数

`diagnostics/regression-summary.tsv` 在九个固定结构及原始 PAE 上复评。官方开源 [IPSAE2 v0.1.11](https://github.com/DunbrackLab/IPSAE2) 的最佳链对 ipSAE_min 与本地计算逐条一致到六位小数，五个 TL1A 样本的 IPSAE2 最佳链对和合并分数也恰好一致。比赛三聚体汇总规则仍待确认。[Pinc](https://git.mpi-cbg.de/tothpetroczylab/Pinc) 在三个 ipSAE_min 为零的实例给出 0.1715、0.1839、0.2172，作为附加诊断保存。Pinc 的原始基准采用 AlphaFold 系列预测，其在 ESMFold2 上的用途和阈值需要独立验证。

## BindCraft 后备

`bindcraft-fallback/` 保存约束设置、轨迹硬上限、靶点输入、参考结构对齐与 CPU 预检。对三个 fixed_2 历史姿态使用目标核心的保手性拟合后抽取共同的重原子接触。ColabDesign 原生输入解析确认 A/B/C 链各 180 个残基，识别 18 个共同接触位置。PyRosetta 已读取三链结构，十个 AlphaFold2 权重文件和所选 soluble MPNN 权重文件通过本地可读性检查。后备为独立骨架历史结合面路线，生成最多四个原始尝试、每条通过轨迹最多两个 MPNN 样本。使用独立的拷贝入口及工作目录。只有 RFD motif 几何检查未达到预定门槛时才调度 `run_if_geometry_failed.sh --geometry-failed`。实际 CUDA 导入与轨迹执行待授权 GPU 作业启动时核验。

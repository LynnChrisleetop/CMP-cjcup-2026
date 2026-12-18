# 两赛道 v06 本地新颖性检查

核查共享项目中 2026-11-25 的 TL1A v06 5 条和 IL-7Rα v06 7 条。两份草稿的 CSV 表头、候选名称、序列字母表、长度、每赛道条数和既有校验和通过本地检查。草稿及候选登记表保持原样。比对在约定的共享机器上运行，未上传候选、未提交，也未运行官网验证。

## 结果

TL1A 的 alt80_L78N 和排在前面的 alt80_design_3_0 含有一个完全相同的连续片段，长度为 77 aa，占较早 80 aa 序列的 96.25%。按局部连续片段解释规则时触发重复风险。建议将 alt80_L78N 作为单独储备。正式系统若以最优全长比对为依据，可能给出不同判定。其余 11 条在现有本地覆盖范围中未发现冲突。[正式规则](https://aiprotein.sjtu.edu.cn/rules)

两赛道均未在本地 PDB、Swiss-Prot 或目标参考集合发现覆盖较早参考序列超过 90% 的完全一致片段。对已取得的同靶点阳性 IL-7Rα 参考，未检测到一致性超过 70% 且候选或参考覆盖至少 80% 的匹配。该组最高命中为 shared_face_03 的 44.0% 一致性，候选覆盖 93.75%，参考覆盖 72.22%。

## 覆盖范围

- 本地 PDB 蛋白 1,120,028 条、UniProtKB/Swiss-Prot 576,073 条，版本和源文件哈希见记录。对一般库的完全一致检查独立于 MMseqs 命中上限。长度不足 16 aa 的短片段不作精确判定。
- TL1A 纳入 592 条现存的专利提取序列，包含抗体、靶点和片段。目前选定参考中缺少可明确标注的公开同靶点 TL1A minibinder 阳性，无法据此完成官方同靶点阈值判断。
- IL-7Rα 纳入 177 条合格专利提取记录以及多组可溯源公开序列。RFdiffusion 共 95 个实测记录，32 个阳性。另含 7OPB 的已验证拮抗蛋白、Maksymenko 等图 S20 的 8 条人工转录序列（6 个阳性）和 AlphaProteo 表 S7 的 3 个阳性。[RFdiffusion 原始论文](https://www.nature.com/articles/s41586-023-06415-8) · [原始测定和序列数据](https://github.com/adaptyvbio/rfdiff_il7ra/tree/main/original_data) · [PDB 7OPB](https://www.rcsb.org/structure/7OPB) · [Maksymenko 论文](https://doi.org/10.1002/advs.202502015) · [AlphaProteo 主报告](https://arxiv.org/abs/2409.08022)
- 同靶点检查同时保留候选和参考分母，查到一侧超阈均标记待复核。专利提取结果中分子类别不明确的匹配需人工核对。官方冻结库、实际对齐实现和未公开跨团队序列均无法用本地流程核实。

novelty-audit.json 提供逐候选证据、数据库范围及 SHA-256。novelty-summary.tsv 汇总状态。targeted-alignments.tsv 保存所有已执行的局部与末端免罚全局配对指标。

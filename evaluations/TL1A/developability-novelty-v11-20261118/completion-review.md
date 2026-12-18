# TL1A v11 可开发性、新颖性与参赛缺口复核

完成时间（UTC）：2026-11-18T09:27:38.206009+00:00。

主候选 **v11_07（E57R）**、备选 **v11_06（E57Q）**；v8_03、v9_02、v10_02、v10_04、v10_05 对照全部保留。旧V11校验清单复验通过。

## 结论与比较

维持主备排序。本轮保留序列，修正完整靶点验证输入，补充独立单体、自缔合、序列/表面风险和公共库筛查。没有足够证据支持仅为降低经验不稳定指数再改序列。两者79/80相同，属于同一骨架/表位家族，不能作为多样性或正交表位证据。

|指标|v11_07|v11_06|v10_05母本|
|---|---:|---:|---:|
|单体AF2 pLDDT均值（2模型）|90.655|92.355|90.583|
|单体/结合态全链CA RMSD最大值 Å|0.902|0.654|0.728|
|自缔合OF3 iPTM最大值（2种子）|0.150|0.175|0.090|
|180 aa靶点OF3最佳binder链对iPTM均值|0.727|0.706|0.668|
|164 aa AF2 ipSAE均值（5模型）|0.634|0.638|0.625|
|164 aa OF3 ipSAE均值（8种子）|0.453|0.438|0.374|
|180 aa AF2 ipSAE均值（2模型）|0.620|0.632|0.613|
|180 aa OF3 ipSAE均值（2种子）|0.408|0.370|0.310|
|pI|5.220|5.104|5.025|
|pH7.4净电荷|-4.462|-5.462|-6.461|
|经验instability指数|59.625|64.440|67.775|
|PDB最高一致性（覆盖≥80%）|0.437|0.437|0.437|
|Swiss-Prot最高一致性（覆盖≥80%）|0.445|0.426|0.439|

ipSAE使用固定提交的原版DunbrackLab脚本，表中PAE/距离阈值10/10 Å，另存15/15敏感性结果。每个模型/种子取三组靶点—binder链对的最大值，再汇总；全部链对、方向及原始输出保留。没有用靶点三聚体自身高分代替binder界面分数。不同模型输出不等于独立生物学重复。

**AF2与OF3的ipSAE仍有差距，不能根据iPTM宣称参赛达标。** 官方写ESMFold2/ipSAE，准确版本、权重、随机种子及阈值尚未取得；本次是独立代理评估，不是官方分数。

## 可开发性与结构边界

主备均80 aa、标准氨基酸，无Cys/Met/Trp，无长疏水连续片段，所查N-X-S/T、NG/NS、DG/DP基序未检出；候选中没有信号肽、标签、Fc或串联功能模块。总体偏酸性，E/K比例均56.25%，仍需关注低复杂度及局部电荷特征。孤立binder疏水残基SASA占比约9%，仅为内部描述量，不能换算成BVP或AC-SINS。

instability指数没有针对本项目从头三螺旋minibinder校准，不等于Tm。单体整体折叠接近结合态；Q备选第二环更稳定，R单体两模型的环位移更不均一，见monomer-review.json。两种子同序列二聚体未形成高置信度自缔合界面，但低iPTM不能证明实验单体性或排除聚集。

旧输入为2RE9可见164 aa核心；本轮按官方O95150 72–251补齐180 aa，重新取得真实ColabFold MMseqs2目标MSA（1024行），三聚体+80 aa binder共620残基。AF2原生Multimer v3，无模板/初始坐标/伪造配对；OF3使用相同目标MSA，binder均query-only。主备及母本各2个AF2模型、2个OF3种子完成。新增N端未直接占据预测界面，第二环仍接近原构象。

所有对称链置换、靶点核心和binder姿态RMSD分别保存；部分OF3靶点核心偏移较大，不能因binder局部叠合好就忽略三聚体整体不确定性。UniProt N133/N229仅有预测糖基化注释；本轮记录未糖基化结构距离，没有宣称糖链兼容。官方N端His标签明确，具体连接肽/表达与糖基化仍待核实。

AC-SINS、BVP、Tm、Tonset、Tagg、表达量、溶解度、KD及功能均未实测。官方可开发性“5项中3项”属于入选后的实验评价，并非本轮必须补做的5项提交前实验。

## 新颖性范围和限制

本地比对PDB蛋白序列 1,120,028 条、Swiss-Prot 2026_04人工审校序列 576,073 条、两件公开TL1A专利表格抽取去重序列 592 条。专利补充含抗体链、靶点及表格片段，保留逐块来源；不是宣传中的84条VH库，也不是已知TL1A minibinder全集。

未触发>70%一致性且≥80%覆盖的本地警报，专利补充未检出≥80%候选覆盖的命中；未检出73 aa连续完全相同片段。隔离的7条自匹配阳性测试通过。

结论仅为**已搜索公开库未见警报，官方新颖性待审核**。MMseqs2是启发式比对；一般蛋白相似不自动等于同靶点阳性违规。官方冻结同靶点阳性minibinder库、准确比对口径及跨团队去重尚不可得。

design-lineage.json记录：de novo长度/二级结构条件生成design_2_0 → v8_03四位点界面优化 → v9_02四位点非界面优化 → v10_05双Pro → E57R/Q。项目输入未使用已知同靶点阳性binder起始序列；这不等于基础模型训练数据或法律新颖性审计。

## 距离提交的缺口及后续

详见competition-gap-matrix.md。优先补齐官方冻结新颖性参考库、官方统一评分、报名/队伍类别及账号上传模板核实。截止 **2026-11-30 23:59:59 北京时间**，截止前可更新；每赛道最多20条，不要求凑满20。candidate-draft仅为内部草案，没有上传或对外发送。

下一次序列优化应以跨模型一致的界面PAE/ipSAE改进为目标，保留当前第二环和主备对照；目前没有明确可开发性缺陷支持盲目改序列。若扩充组合，优先独立骨架/表位，不把单点相邻序列计作多样性。

## 文件索引

- candidate-decision-table.csv/json：主备与母本决策表。
- candidates-and-controls.fasta、candidate-draft/：7条冻结序列及内部主备草案。
- developability.csv/json、surface-residue-profiles.json：序列/表面描述。
- monomer-validation/、monomer-review.json、self-association-of3/：独立折叠、自缔合及原始产物。
- full-target-msa/、full-target-structure-review.json、glycosylation-proximity-review.json：完整输入与结构边界。
- novelty/：公共库、命中、抽取来源、精确窗口扫描、隔离阳性测试。
- ipsae/、ipsae-summary.json：原始分数、方向及链对。
- design-lineage.json、software-versions.json、current-rules-audit.json：来源、版本、规则快照索引。
- 项目runs/TL1A/af2-standard-fulltarget-v11-20261118、of3-fulltarget-v11-20261118：完整目标原始预测。
- previous-v11-integrity.json、final-validation.json、SHA256SUMS：验收及完整性。

来源：[官方规则](https://aiprotein.sjtu.edu.cn/rules)、[官方赛题](https://aiprotein.sjtu.edu.cn/targets)、[原版ipSAE](https://github.com/DunbrackLab/IPSAE/tree/6174cf9e71cb1bd660cc805856a18c4871a6dec3)。

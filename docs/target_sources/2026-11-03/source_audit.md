# 长江杯七靶点：官方规格与结构来源核验

核验日期：2026-11-03。此目录是数据准备暂存区，不是候选设计结果。所有目标均为人源；本轮没有调用模型、重建缺失环区或修改参考结构中的氨基酸。

## 来源与范围

- [赛事靶点页](https://aiprotein.sjtu.edu.cn/targets) 与 [规则页](https://aiprotein.sjtu.edu.cn/rules) 的普通公开 HTTP GET 成功；浏览工具不能直接抽取该 SPA 页面。已保存 HTML。
- HTML 明确引用的[公开静态脚本](https://aiprotein.sjtu.edu.cn/assets/index-BqQgsDdB.js)含七靶点常量。仅将常量作为数据解析，未执行脚本。七组 UniProt、边界、参考结构和链与用户提供材料一致。
- 7 份 UniProt JSON、7 份 RCSB mmCIF、7 份 assembly1 mmCIF、7 份 RCSB entry JSON 已下载；另取 3 份显式 `-1` isoform FASTA，与主记录序列一致。
- `downloads.json`逐项保存 URL、取数时间、字节数和 SHA256。首次 P16871 JSON 超时，随后成功重试；失败记录保留。
- `target_specs.json`记录官方范围、实际切片、边界验证和 UniProt 特征。FASTA是按规则从UniProt生成的派生文件，不伪称赛事网站直接提供的FASTA原件。

## 规格与不能忽略的结构差异

| 目标 | 规则序列 | 长度 | 参考结构／作者链 | 核验提示 |
|---|---|---:|---|---|
| EGFR | P00533-1，1–645 | 645 | 6ARU A | PDB映射UniProt25–640；构建末端含His标签；相对当前UniProt有N540K/E634R差异。规则包括信号肽区，参考构建及坐标不覆盖全部官方目标，不能把参考SEQRES直接当目标序列。 |
| TNF-α | P01375，77–233 | 157 | 1TNF A/B/C | 保留同源三聚体上下文；相对当前UniProt有D219L（目标第143位）。旧seq_dif注释与现存聚合物序列不完全一致，不能照抄旧差异位置。 |
| GLP-1R | P43220，21–139 | 119 | 6X18 R | PDB受体构建映射UniProt24–463，官方开头21–23未在参考构建内。完整原件含受体、激动肽、G蛋白等；裁切外域不代表功能验证或完整活化模型。 |
| TfR1 | P02786，89–760 | 672 | 11QC A/B | 11QC是真实2026条目，非拼写错误；人源外域C2二聚体，无工程突变；构建UniProt122–760，官方89–121未覆盖。 |
| TL1A | O95150，72–251 | 180 | 2RE9 A/B/C | 同源三聚体。每链构建181 aa，比官方180 aa多1个表达相关残基；部分环区无坐标。保留三链并显式标出缺口。 |
| TNFR1 | P19438-1，1–211 | 211 | 9S3I A | 真实2026条目；构建映射UniProt40–201，含额外表达残基。ASU有A/B，但作者生物装配分别是单体，不能据ASU两链宣称天然二聚体。 |
| IL-7Rα | P16871-1，1–236 | 236 | 3DI3 B | 构建UniProt21–239，另有N端GSHM标签；相对当前官方切片的实际差异是I66T（label50）。旧条目记录I138V工程突变，但当前UniProt的138位已为V，不能把旧注释等同于当前序列差异。 |

## 结构使用注意

1. 官方说明序列编号／范围优先、参考结构仅展示。必须保存完整官方目标FASTA；为计算生成的结构裁切属于另一个明确标记的派生文件，不能悄悄改变比赛靶点定义。
2. `raw/<target>/assembly1.cif`保留原始上下文。去除其他蛋白链、糖、标签、水等时，必须写清具体筛选条件，并保留原件用于检查潜在遮挡。
3. 6ARU是EGFR与Cetuximab Fab复合物；其他链是结构背景，不是供复制的参赛结合分子。长江杯要求从头设计，不得拿已知同靶点阳性序列作为亲和力优化起点。
4. IL7RA应保留糖基化风险：3DI3含糖基化受体，条目还记录NAG D2/E2的C1手性 caveat。原件可用于背景审查，不能把这部分糖坐标当作完整、高精度的生理糖链模型。
5. 缺少信号肽坐标通常与成熟蛋白构建有关；这不构成删除官方目标FASTA相应区段的授权。目标的信号肽注释与“参赛设计不得自带信号肽”的规则是两件不同的事。
6. 参考链可能含缺失/构建差异，最终逐残基映射和坐标覆盖率应由共享准备工具生成，并以实际映射报告为准。本规格说明不替代映射验收。
7. `alignment_independent_check.json`把共享工具推断映射与沉积`_struct_ref_seq`逐段交叉核验：七个目标均未出现区段内部编号分歧。沉积引用和当前序列的历史差异仍需分别保存。TL1A的旧引用Q8NFE9是当前O95150的secondary accession。
8. 半全局比对可能将邻近标签“对齐”到官方范围，配置必须显式排除标签的label编号：6ARU A 617–622，6X18受体R对应label链1–32和473–491，2RE9 A/B/C 1，9S3I A/B 1–2，3DI3 B 1–4。应依据实际label链标识填写配置；不要将auth编号当label编号。

## 数据库入口

- [UniProt REST](https://rest.uniprot.org/)
- RCSB：[6ARU](https://www.rcsb.org/structure/6ARU)、[1TNF](https://www.rcsb.org/structure/1TNF)、[6X18](https://www.rcsb.org/structure/6X18)、[11QC](https://www.rcsb.org/structure/11QC)、[2RE9](https://www.rcsb.org/structure/2RE9)、[9S3I](https://www.rcsb.org/structure/9S3I)、[3DI3](https://www.rcsb.org/structure/3DI3)。

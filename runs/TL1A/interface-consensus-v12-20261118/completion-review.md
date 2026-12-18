# TL1A V12：界面共识小范围迭代

完成时间（UTC）：2026-11-18T10:14:37.164363+00:00。

本轮计算主线：**d20_v12_02**；备选：**d20_v12_07**。原v11_07/v11_06及全部旧对照保留，不覆盖旧实验。

## 本轮做了什么

定位完整180 aa靶点下41/45位附近的跨模型局部PAE差异。以AF2 model1和OF3 seed42/43的骨架共同作SolubleMPNN条件设计，固定两个连接环、52–80区间和父本57位；初始仅测试4个单点及2个双点。看到R45K改善后，把同一变化转入Q57备选背景，得到第7条变体。

v12_02 = v11_07 + R45K；v12_07 = v11_06 + R45K。没有引入新疏水残基、Cys或新的模块。

## 匹配条件下的结果

所有下表OF3数据均为完整180 aa目标、同一1024行目标MSA、4个匹配种子42–45；AF2为相同seed42、model1/3、6recycles。ipSAE使用原版固定提交，表中10/10 Å，15/15结果另存。每个预测取三组target/binder链对最大值，排除target/target高分。

|候选|AF2 ipSAE均值|OF3 ipSAE均值|单体AF2 pLDDT均值|OF3第二环相对父本最大RMSD Å|
|---|---:|---:|---:|---:|
|d20_v11_07|0.620|0.398|90.66|0.000|
|d20_v12_02|0.631|0.465|90.35|0.383|
|d20_v11_06|0.632|0.371|92.35|0.266|
|d20_v12_07|0.639|0.444|91.98|0.273|

注意：旧Q57对照行的结构参照为旧R57主候选；两个新变体均对各自直接父本比较。小样本模型/种子不是生物学重复，不作统计显著性或实验结合结论。

- d20_v12_02 对 d20_v11_07：4种子OF3 ipSAE平均变化 +0.067；全新44/45种子变化分别为 +0.072, +0.077；AF2变化 +0.010。内部预定筛查与确认条件：通过。
- d20_v12_07 对 d20_v11_06：4种子OF3 ipSAE平均变化 +0.073；全新44/45种子变化分别为 +0.082, +0.060；AF2变化 +0.007。内部预定筛查与确认条件：通过。

固定父本界面残基对另做PAE比较，避免通过丢弃不确定接触来制造平均PAE下降；配对几何、接触保留率、表位位置Jaccard及所有方向分数见structure-and-interface-review.json。部分距离阈值边缘接触发生变化，不能把小RMSD解释成界面完全不变。

## 哪些方向没有带来收益

|变体|变化|初筛OF3 ipSAE|相对直接父本变化|处理|
|---|---|---:|---:|---|
|d20_v12_01|D38E|0.305|-0.104|not_advanced_after_OF3_decrease|
|d20_v12_02|R45K|0.468|+0.060|internal_shortlist|
|d20_v12_03|R10K|0.302|-0.107|not_advanced_after_OF3_decrease|
|d20_v12_04|E20K|0.005|-0.403|not_advanced_after_OF3_decrease|
|d20_v12_05|D38E,R45K|0.409|+0.001|not_advanced_after_OF3_decrease|
|d20_v12_06|D38E,R10K|0.005|-0.403|not_advanced_after_OF3_decrease|
|d20_v12_07|R45K|0.446|+0.075|internal_shortlist|

D38E、R10K和E20K方向说明：即使多个骨架的序列模型都更偏好某个残基，复合物验证仍可能下降。双点不自动优于单点。本轮保留这些结果，不把未推进的变体误报为缺失结果，也不以延长时间替代方向选择。

## 可开发性、来源及结构产物

新主备另做独立单体AF2、同序列二聚体OF3、序列属性与完整目标模型表面SASA复核；未用这些代理值冒充Tm、BVP、AC-SINS、溶解度或KD。糖基化仍仅为未糖化结构距离提示，不能宣称实验糖链兼容。

公共新颖性库沿用上一轮已校验的PDB、Swiss-Prot 2026_04及两件公开TL1A专利补充序列，7条变体重新比对，未触发本地高相似性警报。官方冻结同靶点阳性库仍未取得，不宣称官方PASS。两个新候选仍属同一三螺旋家族，不能算独立表位备选。

代表结构固定选AF2 model1，原始预测保留。另提供仅重排/最小化侧链的PDB；序列及CA坐标不变，修复后的原子接触检查见representatives。Rosetta能量仅用于物理清理，不作为独立亲和力证据，原生PAE/ipSAE作为排名依据。

## 后续最有价值的提升方向

1. 沿R45K的实测计算证据继续推进，保护D38、R10、E20和第二环；新突变仍使用父本配对、多模型和新种子确认，避免联合过多变化。
2. 最终入选前可扩展完整靶点的AF2模型/独立预测方法；官方ESMFold2/ipSAE准确配置取得后再做官方对齐，不将本地代理分数称为官方达标。
3. 建立独立骨架或不同表位家族，增加参赛组合多样性；不能把同一家族的相邻点突变凑成20条独立候选。
4. 核实实验表达/标签连接肽/糖基化及正式模板；表达、聚集、热稳定性、KD和功能仍需要实验。当前没有对外提交或联系组委会。

## 可复核文件

- selection-initial.json、selection.json、design-audit.json、interface-diagnosis.json：初始设计和适应性分支。
- evaluation-plan.json、holdout-plan.json：结果出来前的内部筛查与新种子安排。
- candidate-decisions.csv/json、gate-checks.json、next-round-shortlist.json：判断依据和当前主备。
- ipsae/、structure-and-interface-review.json、screen-summary.json：原始界面分数和配对几何。
- sequence-screen/、developability-structure-review.json、monomer-review.json、self-association-review.json：新颖性和可开发性代理。
- representatives/：原始AF2代表结构、侧链清理PDB、位移/序列/碰撞核对。
- prior-integrity.json、final-validation.json、SHA256SUMS：旧数据保留及本轮验收。
- 原始全长复合物：相邻af2-interface-consensus-v12-20261118、of3-interface-consensus-v12-20261118、of3-interface-consensus-v12-transfer-20261118、of3-interface-consensus-v12-confirm-20261118。

本轮预处理的残基复制性能问题与MPNN排除氨基酸参数格式错误已修正，重跑完成；初始错误记录保留。没有更改官方资格阈值。比赛规则/报名/提交缺口仍沿用上一轮复核表。

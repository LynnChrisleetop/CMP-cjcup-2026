from pathlib import Path
import re,shutil
r=Path(__file__).resolve().parent;p=r.parents[2]
assert (r/'completion-review.md').exists()
report='TL1A_V11可开发性新颖性与参赛缺口复核_2026-11-18.md'
backup=r/'document-backups';backup.mkdir(exist_ok=True)
files=[p/'README.md',p/'docs/methods-draft.md',p/'docs/decisions.md',p/'docs/questions-to-organizer.md',next((p/'docs/handbook').glob('*.md'))]
for f in files:
 if not (backup/f.name).exists():shutil.copy2(f,backup/f.name)
marker='<!-- v11-developability-20261118 -->'
f=p/'README.md';text=f.read_text()
if marker not in text:
 pos=text.find('\n')+1
 text=text[:pos]+f'\n{marker}\n> **2026-11-18 当前进展：v11_07 主候选、v11_06 备选；计算可开发性、公共库新颖性、完整180 aa靶点与独立折叠复核完成。官方新颖性/评分/报名与上传模板仍待核实，尚未提交。** 见[最新复核](docs/{report})。下方早期日期记录为历史进展。\n'+text[pos:]
 text=text.replace('（v1.1）','（v1.2，含2026-11-18更新）')
 for key,val in {'阶段':'TL1A有2条同家族内部候选；计算筛查完成，官方审核与提交未完成。','截止日期':'2026-11-30 23:59:59 北京时间；截止前允许更新。','主生成工具':'当前候选来自BoltzGen 0.3.2三螺旋生成与SolubleMPNN局部优化；AF2/OF3独立验证。','GPU':'EnzymeDesign L4，按用户授权使用月付GPU；结果保存共享目录。','下一次复查':'取得官方冻结参考库、统一评分配置或上传模板后更新。'}.items():
  text=re.sub(r'^\| '+re.escape(key)+r' \|.*$',f'| {key} | {val} |',text,flags=re.M)
 text=text.replace('以 [CPU 准备进展](docs/CPU准备进展_2026-11-11.md) 为当前状态入口；先完成运行环境准备和 GPU 验收，再生成候选。',f'以[最新复核报告](docs/{report})及其参赛缺口表为当前状态入口。')
 f.write_text(text)
hand=next((p/'docs/handbook').glob('*.md'));text=hand.read_text()
if marker not in text:
 text=text.replace('_版本：v1.1｜制定日期：2026-11-02｜修订：2026-11-02 晚','_版本：v1.2｜制定日期：2026-11-02｜修订：2026-11-18')
 pos=text.find('\n',text.find('_版本：'))+1
 text=text[:pos]+f'\n{marker}\n## 2026-11-18 当前执行更新\n\nTL1A主候选v11_07、备选v11_06，旧对照保留；计算筛查完成，官方审核未完成。详见[本轮复核](../{report})。\n\n截止为北京时间2026-11-30 23:59:59，截止前可更新；同靶点已知minibinder在覆盖≥80%时一致性须≤70%；官方TL1A区间72–251共180 aa，三聚体、N端His标签。公共库筛查不等于官方新颖性通过。官方ESMFold2/ipSAE准确配置与冻结参考库仍待取得。可开发性5项中3项为入选后的实验评价，未伪报实测。\n\n当前路线为BoltzGen/SolubleMPNN及有限位点改造、AF2/OF3独立验证。报名/队伍类别/上传模板待核实；GPU环境与候选生成已完成，未提交。以下11月2日初始路线与状态保留为历史；冲突的日期、状态和规则以本更新及官网为准。\n'+text[pos:]
 hand.write_text(text)
(p/'docs/methods-draft.md').write_text("""# 方法摘要草稿（2026-11-18，未提交）

仅记录已执行步骤；官网模板与字数限制待核实。

赛道：TL1A minibinder。当前v11_07主候选、v11_06备选，均80 aa，同一三螺旋家族。官方靶点O95150 72–251共180 aa三聚体。

来源：BoltzGen 0.3.2在2RE9可见164 aa靶点三聚体上，以binder长度80和H22-U7-H22-U7-H22二级结构条件从头生成；未输入已知同靶点阳性binder序列。design_2_0经SolubleMPNN v_48_020受限位点优化形成v8/v9，随后连接环优化为v10_05，E57R/E57Q形成v11_07/v11_06。逐级序列、差异及来源哈希见本轮design-lineage.json。

验证：ColabFold 1.5.5 / alphafold-colabfold 2.3.6原生Multimer v3，真实目标MSA、binder query-only，无模板/初始坐标；独立OF3多种子复核。旧164 aa输入下主备与母本各5个AF2模型、8个OF3种子。本轮官方180 aa区间重新搜索1024行目标MSA，主备和母本各2个AF2模型、2个OF3种子；独立单体AF2 4条×2模型，同序列二聚体OF3 3条×2种子。本轮新增26个预测。代理结果不冒充官方ESMFold2结果。

筛查：Biopython序列描述及SASA、单体/结合态构象、第二环、自缔合和糖基化接近性；原版固定提交ipSAE，10/10与15/15 Å阈值，单独记录binder界面。PDB、Swiss-Prot 2026_04和两件公开TL1A专利补充序列进行本地MMseqs2比对，另作73 aa精确扫描及隔离自匹配阳性测试。原始数据、数量及限制见复核报告。

选择：v11_07主候选、v11_06为连接环/单体稳定性备选；79/80相同，不算独立家族。原v8_03、v9_02、v10_02、v10_04、v10_05对照不变，本轮未改候选序列。

限制：公共库未见警报不等于官方新颖性通过；官方冻结参考库及准确统一评分配置未取得。没有KD、功能、表达、溶解度、AC-SINS、BVP或NanoDSF实测。报名、队伍类别及上传模板待核实，未提交或发送对外消息。
""")
f=p/'docs/decisions.md';text=f.read_text()
if 'D-20261118-V11-SCREEN' not in text:
 text+=f'\n\n## D-20261118-V11-SCREEN 主备冻结及提交缺口复核\n\n- 用户指定v11_07为主、v11_06为备选，保留旧对照；计算筛查支持维持排序。\n- 新增完整180 aa靶点、单体/自缔合、原版ipSAE及公共库筛查，序列不变；原V11 537文件完整性复验通过。\n- 当前共享L4/月付GPU按用户授权使用，取代早期仅Trisol有界小试的阶段安排。\n- 规则更新与缺口见[复核报告]({report})；官方冻结库/评分/报名与模板待核实，未提交。\n- 后续以跨模型界面PAE/ipSAE或实验改善驱动序列变更，保留主备对照，不单凭经验不稳定指数改造。\n'
 f.write_text(text)
f=p/'docs/questions-to-organizer.md';text=f.read_text()
if marker not in text:
 text+=f'\n\n{marker}\n## 2026-11-18 公开信息复核（未对外发送）\n\n官网已明确北京时间截止、截止前可更新、同靶点minibinder≥80%覆盖时一致性≤70%、TL1A范围72–251和N端His标签。原问题中的这些事项已部分或全部解决。仍待核实冻结参考库和比对口径、ESMFold2/ipSAE准确配置、实验连接肽及糖基化、账号模板和报名类别。详见[最新复核]({report})。\n'
 f.write_text(text)
print('current documents updated; original copies preserved')

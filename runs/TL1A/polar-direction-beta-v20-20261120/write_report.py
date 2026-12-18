
from pathlib import Path
import json,csv,datetime
r=Path(__file__).resolve().parent
def read(n,default=[]):
 p=r/n;return json.loads(p.read_text()) if p.exists() else default
lines=['# V20：保留β核心，优化极性配对与结合方向','',
'日期：2026-11-20；更新 UTC：'+datetime.datetime.now(datetime.timezone.utc).isoformat(),'',
'## 设计与实际筛选','',
'首先对 V19 QE 父本测试−25°、0°、+25°方向，RFD3 partial_t=5，seeds2001/2002，固定靶点与binder核心骨架/序列，核心侧链允许调整。明确指定靶点Q221 NE2为供体、E222 OE2为受体。UniProt221/222对应164 aa目标核心134/135。KN表位的尝试因糖基位点距离不足未进入生成。',
'12个生成骨架中6个通过几何筛选，但0个通过完整极性筛选。条件输入不是实际氢键证据。HBPLUS未安装，采用独立Rosetta HBondSet检查实际跨链氢键。',
'随后对QE父本可动位点44/74/75/76分别测试D/N/E/Q，共16个单点变体。用短程原子对/角度约束引导配对、调整侧链和刚体方向，骨架内部几何不变；随后移除全部约束，整体保序列侧链重排与chi最小化，再筛选。约束中间结构只留作诊断，不送入盲验证。V20没有运行MPNN。',
'实际氢键筛选：能量<−0.1 REU、供受体距离≤3.5 Å、D–H–A角≥120°；GLU两个羧酸氧视为化学等价。还要求两处目标配对、氢键数量增加、未满足极性不增加、界面能量改善且≤0、形状互补≥0.45、糖基位点距离≥8 Å、无骨架碰撞。','',
'|变体|配对数|强氢键数|dG REU|形状互补|未满足极性|通过|','|---|---:|---:|---:|---:|---:|---|']
for x in read('direct-polar-summary.json'):
 m=x['polar_metrics'];lines.append(f"|{x['id']}|{m['matched_requested_sites']}|{m['strong_interface_hbond_count']}|{m['dG_REU']:.3f}|{m['shape_complementarity']:.3f}|{m['delta_unsatisfied_Hbonds']}|{x['polar_gate_pass']}|")
lines+=['','## 折叠与无约束复核','','单体AF2 models1/3、seed42、6 recycles，query-only，无模板/初始坐标。两模型均要求pLDDT≥80、设计CA RMSD≤2.5 Å、β≥20且多于α。',
'','|候选|最低pLDDT|最大CA RMSD Å|折叠通过|','|---|---:|---:|---|']
for x in read('fold-screen-summary.json'):lines.append(f"|{x['id']}|{x['minimum_monomer_pLDDT']:.3f}|{x['maximum_monomer_RMSD_A']:.3f}|{x['fold_gate_pass']}|")
for x in read('final-polar-summary.json'):
 m=x['final_polar_metrics'];b=x['parent_polar_metrics']
 lines += ['',f"**{x['id']}** 最终独立重打包：两处配对保留={m['matched_requested_sites']==2}；强氢键 {b['strong_interface_hbond_count']}→{m['strong_interface_hbond_count']}；dG {b['dG_REU']:.3f}→{m['dG_REU']:.3f} REU；未满足极性 {b['delta_unsatisfied_Hbonds']}→{m['delta_unsatisfied_Hbonds']}；复核通过={x['final_polar_gate_pass']}。"]
lines+=['','固定核心独立验证见fold-core-audit.json，单体20个固定β位点全部保持β；核心CA RMSD约0.90/0.94 Å。','',
'## 标准目标MSA复合物盲验证','',
'完整目标180 aa×3 + binder80 aa；标准目标MSA1024行，SHA256 5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0。Binder query-only，无模板、无设计坐标、无设计约束。AF2-Multimer v3 models1/3 seed42 6 recycles；OF3 seeds42–45各1sample。',
'主选d20_v12_02、备选d20_v12_07、alt80_design_3_0保留。复用相同参数、MSA及OF3版本的V16冻结复合物对照18个，按原manifest核验72个关键文件；这些不是V20新预测。V20单体筛选重新预测了三条对照。',
'','|候选|引擎|n|平均ipSAE10|平均binder pLDDT|平均姿态RMSD Å（稳定目标核心对齐）|','|---|---|---:|---:|---:|---:|']
flat=[]
for x in read('summary.json'):
 for engine in ['AF2','OF3']:
  y=x[engine];row={'id':x['id'],'engine':engine,'n':y['n']}
  for k in ['ipSAE10','binder_pLDDT','binder_pose_CA_RMSD_stable_core_A']:row[k]=y[k]['mean'] if k in y else None
  flat.append(row);lines.append('|'+ '|'.join(str(row[k]) for k in row)+'|')
if flat:
 with (r/'comparison.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(flat[0]));w.writeheader();w.writerows(flat)
lines+=['','## 盲预测极性复核','','直接审查预测坐标，不重排、不最小化；Rosetta补氢后按同一几何阈值检查。六个预测中两处目标配对均未检出，见blind-polar-audit.json。审计脚本的递归结构复制性能问题已修复，未修改预测产物，见audit-repair.json。']
decision=read('decisions.json',{})
if decision:lines+=['','## 结论','']+['- '+s for s in decision['conclusions']]
lines+=['','## 限制','','Rosetta REU不是实验自由能，局部氢键优化不能代替独立结合预测。糖基位点距离为代理筛选，未显式模拟糖链。没有实验结合证据；本地新颖性筛选不能声明官方PASS。两张L4完成本地计算，OF3使用已有服务，本轮未新开A100。']
(r/'REPORT.md').write_text('\n'.join(lines)+'\n')
print('report updated')

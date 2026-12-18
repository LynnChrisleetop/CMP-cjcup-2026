
from pathlib import Path
import json,csv,datetime
r=Path(__file__).resolve().parent
def read(f,default=[]):
 p=r/f;return json.loads(p.read_text()) if p.exists() else default
parents=read('parents-v2.json');geo=read('geometry-summary.json');fold=read('fold-screen-summary.json');summ=read('summary.json');interfaces=read('interface-review.json')
text=['# V19：保留β核心，局部重塑表面环与β链段','','日期：2026-11-20（Asia/Shanghai）','记录更新时间 UTC：'+datetime.datetime.now(datetime.timezone.utc).isoformat(),'',
'## 输入修复与设计范围','',
'首批12个结构的热点误用了完整目标编号，当前164 aa核心PDB实际已重新从1编号，导致热点错位16个残基。首批全部排除，保留错误输入及输出，不用于筛选和成功率。修复后热点明确为UniProt129/130→PDB42/43、UniProt221/222→PDB134/135；氨基酸身份、完整目标序列映射及父本实际接触距离均单独核验。',
'',
'正式重跑采用RFD3局部扩散，噪声5/10 Å，seeds1911/1912，共12个结构。靶点三聚体核心和binder保留核心固定坐标及序列；放开连续的表面环/暴露β链段，链长仍为80 aa，不插入或删除残基。初轮孤立可动位点过于受限，正式重跑改为连续片段。',
'',
'|父本骨架|可动残基|固定残基|其中固定β残基|','|---|---:|---:|---:|']
for x in parents:text.append(f"|{x['backbone_id']}|{len(x['remodel_positions'])}|{len(x['fixed_positions'])}|{x['fixed_beta_residues']}|")
text+=['','固定/可动坐标和序列掩码已在模型输入解析后验证；RFD3权重SHA256及源码版本记录在provenance.json。输入目标结构继承的局部肽键几何异常另存input-peptide-bond-audit.json；位于非设计环区，未以此断言目标实验构象。','',
'## 正式几何筛选','','保留核心CA RMSD<0.15 Å、目标RMSD<0.1 Å；可动区域变化≥0.25 Å；β残基≥24且多于α；检查链连续性、骨架碰撞、两个正确热点接触、糖基位点/不确定环距离≥8 Å。允许埋藏面积最多下降10%用于探索；这不代表界面面积已改善。SASA用同一100点/原子的算法比较，非实验亲和力。',
'',
'|结构|父本|可动区RMSD Å|固定核心RMSD Å|β残基|binder埋藏面积/父本|通过|','|---|---|---:|---:|---:|---:|---|']
for x in geo:text.append(f"|{x['id']}|{x['parent_backbone']}|{x['remodel_CA_RMSD_A']:.3f}|{x['fixed_core_CA_RMSD_A']:.4f}|{x['beta_residues']}|{x['burial_ratio']:.3f}|{x['geometry_pass']}|")
text+=['','## 保留核心的序列设计与折叠筛选','','SolubleMPNN仅设计可动区域，核心固定位置JSON留档，并逐条核对输出序列的核心保持不变。候选包括符合序列代理筛选的RFD3原生序列及不同温度的MPNN序列。',
'',
'AF2单体models1/3、seed42、6recycles，query-only MSA，无模板、无初始设计坐标。两模型均需pLDDT≥80、相对设计骨架CA RMSD≤2.5 Å、β残基≥20且多于α。',
'',
'|序列|最低pLDDT|最大骨架RMSD Å|通过|','|---|---:|---:|---|']
for x in fold:text.append(f"|{x['id']}|{x['minimum_monomer_pLDDT']:.2f}|{x['maximum_monomer_RMSD_A']:.3f}|{x['fold_gate_pass']}|")
text+=['','入选项的固定核心独立复核见fold-core-audit.json：两模型中核心β位点均保持β构象，固定核心CA RMSD低于2 Å。', '', '## 序列确定后的界面复核','','使用匹配的保序列整体侧链重排和chi最小化；骨架不动，Rosetta ref2015，分离态重排。dSASA为界面两侧合计，与上表binder单侧埋藏面积不同；REU不是实验自由能。该诊断不替代独立复合物预测。',
'',
'|序列|父本→新dG REU|父本→新形状互补|父本→新dSASA Å²|父本→新未满足极性|','|---|---:|---:|---:|---:|']
for x in interfaces:
 a=x['parent_metrics'];b=x['metrics'];text.append('|'+x['id']+'|'+'|'.join(f"{a[k]:.2f} → {b[k]:.2f}" for k in ['dG_REU','shape_complementarity','total_interface_dSASA_A2','delta_unsatisfied_Hbonds'])+'|')
text+=['','## 标准目标MSA盲验证','','完整目标180 aa×3，binder80 aa。AF2-Multimer v3 models1/3、seed42、6recycles；OF3 seeds42–45。标准目标MSA为1024行，SHA256：5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0；binder只有自身序列；无模板、无设计初始坐标。',
'',
'主选d20_v12_02、备选d20_v12_07、alt80_design_3_0保留。沿用同模型版本和同参数的V16冻结对照结果，文件哈希核验，明确不计为本轮新预测。',
'',
'|序列|引擎|数量|平均ipSAE10|平均binder pLDDT|平均稳定核心对齐后姿态RMSD Å|','|---|---|---:|---:|---:|---:|']
flat=[]
for x in summ:
 for e in ['AF2','OF3']:
  y=x[e];values=[x['id'],e,str(y['n'])];row={'id':x['id'],'engine':e,'n':y['n']}
  for field in ['ipSAE10','binder_pLDDT','binder_pose_CA_RMSD_stable_core_A']:
   values.append(f"{y[field]['mean']:.4f}" if field in y else 'pending')
   if field in y:row[field]=y[field]['mean']
  text.append('|'+'|'.join(values)+'|');flat.append(row)
if flat:
 with (r/'comparison.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in flat for k in x)));w.writeheader();w.writerows(flat)
decision=read('decisions.json',{})
if decision:text+=['','## 本轮结论','']+['- '+x for x in decision['conclusions']]
text+=['','## 限制','','所有结果均为计算证据，未做实验结合验证。未显式建模糖链，几何距离不能证明糖链无碰撞。本地新颖性检查不能宣称赛事官方PASS。RFD3与AF2使用两张L4，OF3调用已有服务；本轮未新开A100。']
(r/'REPORT.md').write_text('\n'.join(text)+'\n')
print('report written',len(geo),len(fold),len(summ))

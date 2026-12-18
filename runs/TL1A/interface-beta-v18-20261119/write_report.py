
from pathlib import Path
import json,csv,datetime
r=Path(__file__).resolve().parent
def read(f,default=[]):
 p=r/f;return json.loads(p.read_text()) if p.exists() else default
rows=read('interface-screen.json');fold=read('fold-screen-summary.json');summary=read('summary.json')
text=['# V18：β骨架界面包埋与侧链互补优化','',datetime.datetime.now(datetime.timezone.utc).isoformat(),'',
'沿用V17三个折叠通过的独立β骨架和对应代表序列，保持骨架内部构象、靶点骨架和非界面序列。先测试每骨架5个固定姿态接近/横移条件，15个均未通过综合筛选。随后每骨架测试8个局部平移/倾斜起点，加入两轮binder刚体/chi最小化和界面重设计；骨架内部构象不变，筛选要求最终CA位移≤6 Å。以父本单体残基SASA≥20 Å²、与目标CA距离<9 Å定义可设计界面位置；Gly/Pro保留，禁止新引入Cys/Gly/Pro。','',
'先对整个复合物做保序列侧链重排和chi最小化，再进行界面设计。Rosetta ref2015打分，仅用作模型内筛选；REU不是实验自由能。原始准备方式导致分离重排能量差异常放大，已弃用于排名，修复前输出仍保留以便复核。','',
'预设筛选：相对匹配父本dG至少改善3 REU、总界面dSASA增加至少5%、形状互补≥max(0.5,父本-0.02)、新增未满足氢键基团≤2、最终dG<0；保留序列可开发性代理及糖基位点/不确定环距离检查。dSASA为两侧合计，不能与V17单独binder埋藏面积直接等同。','',
'## 界面筛选','','|设计|父本→新dG REU|父本→新dSASA Å²|父本→新形状互补|父本→新未满足极性|通过|','|---|---:|---:|---:|---:|---|']
for x in rows:
 if 'metrics' not in x:continue
 a=x['parent_metrics'];b=x['metrics']
 text.append('|'+x['id']+'|'+ '|'.join(f"{a[k]:.2f} → {b[k]:.2f}" for k in ['dG_REU','total_interface_dSASA_A2','shape_complementarity','delta_unsatisfied_Hbonds'])+'|'+str(x['interface_gate_pass'])+'|')
text+=['','联合门槛未通过时，另设明确标注的探索分支：dG至少改善5 REU、形状互补提高≥0.05且≥0.5、未满足极性不增加、保留至少90%父本埋藏面积，并满足原序列与几何检查。这不算包埋优化通过；只用于检验侧链互补改善能否转化为独立预测证据。', '', '## 折叠筛选','','AF2单体models1/3，query-only MSA，seed42，6recycles，无模板、无设计初始坐标；两模型均需pLDDT≥80、骨架RMSD≤2.5 Å、β残基≥20且多于α。','',
'|序列|最低pLDDT|最大RMSD Å|通过|','|---|---:|---:|---|']
for x in fold:text.append(f"|{x['id']}|{x['minimum_monomer_pLDDT']:.2f}|{x['maximum_monomer_RMSD_A']:.2f}|{x['fold_gate_pass']}|")
text+=['','## 独立复合物验证','','完整180 aa目标三聚体；目标标准MSA SHA256：5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0。AF2-Multimer v3 models1/3、6recycles、seed42；OF3 seeds42–45。Binder仅自身序列；无模板、无设计初始坐标。','',
'原主选d20_v12_02、备选d20_v12_07和alt80_design_3_0沿用同一版本、相同参数的冻结V16对照，明确不计为V18新预测。','',
'|序列|AF2数量/平均ipSAE10|OF3数量/平均ipSAE10|','|---|---:|---:|']
for x in summary:
 text.append('|'+x['id']+'|'+'|'.join(str(x[e]['n'])+'/'+(f"{x[e]['ipSAE10']['mean']:.4f}" if x[e]['n'] else 'pending') for e in ['AF2','OF3'])+'|')
decision=read('decisions.json',{})
if decision:text+=['','## 决策','']+['- '+x for x in decision['conclusions']]
text+=['','## 边界','','未显式建模糖链；几何与Rosetta指标均不能证明实际结合。无实验验证；本地新颖性检查不等于赛事官方PASS。L4用于AF2，OF3使用已有远程服务；本轮未新开A100。']
(r/'REPORT.md').write_text('\n'.join(text)+'\n')
print('report saved',len(rows),len(fold),len(summary))

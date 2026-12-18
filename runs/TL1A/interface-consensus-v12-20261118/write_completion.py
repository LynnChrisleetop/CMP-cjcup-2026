from pathlib import Path
import json,csv,statistics,datetime,hashlib
r=Path(__file__).resolve().parent;p=r.parents[2];runs=p/'runs/TL1A'
rows=json.loads((r/'structure-and-interface-review.json').read_text())
summ={x['id']:x for x in json.loads((r/'screen-summary.json').read_text())}
sel=json.loads((r/'selection.json').read_text());seqs=json.loads((r/'sequences.json').read_text())
mono=json.loads((r/'monomer-review.json').read_text());dimers=json.loads((r/'self-association-review.json').read_text())
surface={x['id']:x for x in json.loads((r/'developability-structure-review.json').read_text())}
nov={x['id']:x for x in json.loads((r/'sequence-screen/novelty-summary.json').read_text())['rows']}
assert len(rows)==44 and len(mono)==10 and len(dimers)==10
gates=[];decisions=[]
for item in sel:
 sid=item['id'];parent=item['parent'];sr=summ[sid];initial=[x for x in rows if x['id']==sid and x['engine']=='OF3' and x['replicate'] in ['seed42','seed43']]
 assert len(initial)==2
 delta=[]
 for x in initial:
  base=next(y for y in rows if y['id']==parent and y['engine']=='OF3' and y['replicate']==x['replicate'])
  delta.append(x['ipSAE10']-base['ipSAE10'])
 decision={'id':sid,'parent':parent,'mutations':','.join(item['mutations']),'initial_OF3_ipSAE10_mean':statistics.mean(x['ipSAE10'] for x in initial),'initial_OF3_paired_delta_mean':statistics.mean(delta),'initial_OF3_paired_delta_min':min(delta),'AF2_ipSAE10_mean':sr.get('AF2',{}).get('ipSAE10_mean'),'AF2_paired_delta':sr.get('AF2',{}).get('paired_ipSAE10_delta_mean'),'public_novelty_alert':any(nov[sid][db]['high_similarity_alerts'] for db in ['pdb','swissprot','patent'])}
 if sid in ['d20_v12_02','d20_v12_07']:
  assert sr['AF2']['n']==2 and sr['OF3']['n']==4
  hold=[x for x in rows if x['id']==sid and x['engine']=='OF3' and x['replicate'] in ['seed44','seed45']]
  hd=[x['ipSAE10']-next(y for y in rows if y['id']==parent and y['engine']=='OF3' and y['replicate']==x['replicate'])['ipSAE10'] for x in hold]
  checks={'prespecified_initial_OF3_mean_delta':statistics.mean(delta)>=.015,'prespecified_each_initial_delta_floor':min(delta)>=-.005,'prespecified_AF2_delta_floor':sr['AF2']['paired_ipSAE10_delta_mean']>=-.01,'prespecified_AF2_pLDDT_floor':sr['AF2']['paired_pLDDT_delta_mean']>=-1,'both_holdout_deltas_positive':all(x>0 for x in hd),'preferred_loop_RMSD_below1A':max(sr[e]['loop2_RMSD_max_A'] for e in ['AF2','OF3'])<=1,'public_novelty_no_alert':not decision['public_novelty_alert']}
  gate={'id':sid,'parent':parent,'checks':checks,'internal_computational_gates_passed':all(checks.values()),'holdout_paired_ipSAE_deltas':hd,'holdout_mean_delta':statistics.mean(hd),'scope':'Internal engineering evidence only; not official qualification or measured binding'}
  gates.append(gate);decision.update(status='internal_shortlist' if all(checks.values()) else 'retain_old_parent_pending',holdout_delta=statistics.mean(hd))
 else:
  decision.update(status='not_advanced_after_OF3_decrease' if statistics.mean(delta)<.015 else 'not_advanced_over_better_single_mutant',holdout_delta=None)
 decisions.append(decision)
(r/'candidate-decisions.json').write_text(json.dumps(decisions,indent=2))
with (r/'candidate-decisions.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(decisions[0]));w.writeheader();w.writerows(decisions)
(r/'gate-checks.json').write_text(json.dumps(gates,indent=2))
passed={x['id'] for x in gates if x['internal_computational_gates_passed']}
priority='d20_v12_02' if 'd20_v12_02' in passed else 'd20_v11_07'
backup='d20_v12_07' if 'd20_v12_07' in passed else 'd20_v11_06'
short={'priority':priority,'backup':backup,'previous_priority_retained':'d20_v11_07','previous_backup_retained':'d20_v11_06','additional_controls':['d20_v10_05','d20_v8_03','d20_v9_02','d20_v10_02','d20_v10_04'],'official_qualification':'pending','experimental_binding':'not_measured','sequence_family':'same design_2_0 family; not independent epitope diversity','sequences':{sid:seqs[sid] for sid in [priority,backup]},'representatives':{sid:str(r/'representatives'/sid/'sidechain_refined.pdb') for sid in [priority,backup] if sid.startswith('d20_v12')}}
(r/'next-round-shortlist.json').write_text(json.dumps(short,indent=2))
(r/'shortlist-and-controls.fasta').write_text(''.join('>'+sid+'\n'+seqs[sid]+'\n' for sid in dict.fromkeys([priority,backup,'d20_v11_07','d20_v11_06',*short['additional_controls']])))
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
lines=['# TL1A V12：界面共识小范围迭代',f'\n完成时间（UTC）：{now}。\n',f'本轮计算主线：**{priority}**；备选：**{backup}**。原v11_07/v11_06及全部旧对照保留，不覆盖旧实验。','\n## 本轮做了什么\n','定位完整180 aa靶点下41/45位附近的跨模型局部PAE差异。以AF2 model1和OF3 seed42/43的骨架共同作SolubleMPNN条件设计，固定两个连接环、52–80区间和父本57位；初始仅测试4个单点及2个双点。看到R45K改善后，把同一变化转入Q57备选背景，得到第7条变体。','\nv12_02 = v11_07 + R45K；v12_07 = v11_06 + R45K。没有引入新疏水残基、Cys或新的模块。','\n## 匹配条件下的结果\n','所有下表OF3数据均为完整180 aa目标、同一1024行目标MSA、4个匹配种子42–45；AF2为相同seed42、model1/3、6recycles。ipSAE使用原版固定提交，表中10/10 Å，15/15结果另存。每个预测取三组target/binder链对最大值，排除target/target高分。\n','|候选|AF2 ipSAE均值|OF3 ipSAE均值|单体AF2 pLDDT均值|OF3第二环相对父本最大RMSD Å|\n|---|---:|---:|---:|---:|']
for sid in ['d20_v11_07','d20_v12_02','d20_v11_06','d20_v12_07']:
 s=summ[sid];m=[x['pLDDT'] for x in mono if x['id']==sid]
 lines.append(f"|{sid}|{s['AF2']['ipSAE10_mean']:.3f}|{s['OF3']['ipSAE10_mean']:.3f}|{statistics.mean(m):.2f}|{s['OF3']['loop2_RMSD_max_A']:.3f}|")
lines.append('\n注意：旧Q57对照行的结构参照为旧R57主候选；两个新变体均对各自直接父本比较。小样本模型/种子不是生物学重复，不作统计显著性或实验结合结论。\n')
for g in gates:
 sid=g['id'];s=summ[sid]
 lines.append(f"- {sid} 对 {g['parent']}：4种子OF3 ipSAE平均变化 {s['OF3']['paired_ipSAE10_delta_mean']:+.3f}；全新44/45种子变化分别为 "+', '.join(f'{v:+.3f}' for v in g['holdout_paired_ipSAE_deltas'])+f"；AF2变化 {s['AF2']['paired_ipSAE10_delta_mean']:+.3f}。内部预定筛查与确认条件："+('通过。' if g['internal_computational_gates_passed'] else '未全部通过，保留旧父本。'))
lines.append('\n固定父本界面残基对另做PAE比较，避免通过丢弃不确定接触来制造平均PAE下降；配对几何、接触保留率、表位位置Jaccard及所有方向分数见structure-and-interface-review.json。部分距离阈值边缘接触发生变化，不能把小RMSD解释成界面完全不变。\n')
lines.append('## 哪些方向没有带来收益\n\n|变体|变化|初筛OF3 ipSAE|相对直接父本变化|处理|\n|---|---|---:|---:|---|')
for x in decisions:
 lines.append(f"|{x['id']}|{x['mutations']}|{x['initial_OF3_ipSAE10_mean']:.3f}|{x['initial_OF3_paired_delta_mean']:+.3f}|{x['status']}|")
lines.append("""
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
""")
(r/'completion-review.md').write_text('\n'.join(lines))
(p/'docs/TL1A_V12界面共识迭代与R45K复核_2026-11-18.md').write_text('\n'.join(lines))
(r/'completion-review.json').write_text(json.dumps({'completed_utc':now,'shortlist':short,'gates':gates,'new_variants':7,'new_predictions':{'complex_AF2':10,'complex_OF3':22,'monomer_AF2':4,'selfassociation_OF3':4},'new_predictions_total':40,'scored_complex_structures':44,'experimental_validation':'not_performed','official_qualification':'pending'},indent=2))
print(json.dumps({'shortlist':short,'gates':gates},indent=2))

from pathlib import Path
import json,csv,datetime,hashlib,shutil
r=Path(__file__).resolve().parent;p=r.parents[2];runs=r.parent
validation=json.loads((r/'final-data-validation.json').read_text());assert validation['status']=='complete'
assert json.loads((r/'refresh-status.json').read_text())['stage']=='complete'
data=json.loads((r/'independent-prediction-review.json').read_text());records=data['records'];summaries=data['summary']
scope=json.loads((r/'round-scope.json').read_text());locked=json.loads((r/'locked-shortlist.json').read_text())
seqs=json.loads((runs/'af2-diversity-v13-20261118/sequences.json').read_text())
ids=scope['native_representatives_both_engines']+scope['MPNN_initial_OF3_screen']+scope['conservative_variants_both_engines']+scope['contact_probe_both_engines']
assert len(ids)==len(set(ids))==23
assert sum(not x.get('reused_frozen_control',False) for x in records)==validation['counts']['AF2_complex_predictions']+validation['counts']['OF3_complex_predictions_including_fresh_control']
folds=json.loads((r/'independent-fold-review.json').read_text());glyco=json.loads((r/'glycosylation-proximity-review.json').read_text())['records']
parents={x['id']:x['source_backbone'] for x in json.loads((r/'mpnn-validation-selection.json').read_text())['items']}
for f in ['alt3-interface-consensus/selection.json','alt3-contact-probe/selection.json']:
 parents.update({x['id']:x['source_backbone'] for x in json.loads((r/f).read_text())})
rows=[]
for sid in ids:
 rec={'id':sid,'length':len(seqs[sid]),'sequence_sha256':hashlib.sha256(seqs[sid].encode()).hexdigest(),'parent':parents.get(sid),'official_qualification':None}
 for engine in ['AF2','OF3']:
  rr=[x for x in records if x['id']==sid and x['engine']==engine]
  rec[engine+'_n']=len(rr)
  for metric,field in [('ipSAE10','binder_pair_ipSAE_10'),('pLDDT','binder_pLDDT')]:
   vals=[x[field] for x in rr]
   rec[engine+'_'+metric+'_mean']=sum(vals)/len(vals) if vals else None
   rec[engine+'_'+metric+'_min']=min(vals) if vals else None
  parent=parents.get(sid);deltas=[]
  if parent:
   for x in rr:
    prs=[q for q in records if q['id']==parent and q['engine']==engine and q['replicate']==x['replicate']]
    if prs:deltas.append(x['binder_pair_ipSAE_10']-prs[0]['binder_pair_ipSAE_10'])
  rec[engine+'_paired_parent_mean_delta']=sum(deltas)/len(deltas) if deltas else None
  rec[engine+'_paired_parent_all_positive']=all(x>0 for x in deltas) if deltas else None
 rr=[x for x in records if x['id']==sid];rec['max_old_epitope_Jaccard']=max(x['old_epitope_position_Jaccard'] for x in rr)
 ff=[x for x in folds if x['id']==sid];rec['strict_low_TM_fold_diversity']=bool(ff) and all(x['strict_low_TM_fold_diversity'] for x in ff)
 rec['max_TM_vs_old']=max((max(v.values()) for x in ff for v in x['TM_vs_locked'].values()),default=None)
 rec['minimum_glycosite_ND2_A']=min((x['closest']['distance_ND2_to_binder_A'] for x in glyco if x['id']==sid),default=None)
 rec['worst_replica_interface_score']=min(rec['AF2_ipSAE10_min'],rec['OF3_ipSAE10_min']) if rec['AF2_n'] and rec['OF3_n'] else None
 rec['decision']='research_only_not_promoted'
 if not rec['AF2_n']:rec['decision']='OF3_screen_only_not_advanced'
 elif rec['OF3_ipSAE10_min']==0:rec['decision']='no_consistent_OF3_interface_not_advanced'
 elif rec['AF2_ipSAE10_min']==0:rec['decision']='AF2_inconsistent_not_advanced'
 rec['strict_low_overlap_epitope_demonstrated']=bool(rec['AF2_n'] and rec['OF3_n'] and rec['AF2_ipSAE10_min']>0 and rec['OF3_ipSAE10_min']>0 and rec['max_old_epitope_Jaccard']<=.2 and all(x['new_patch_contact_positions'] for x in rr))
 rows.append(rec)
(r/'candidate-decisions.json').write_text(json.dumps(rows,indent=2))
with (r/'candidate-decisions.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
strict=[x['id'] for x in rows if x['AF2_n'] and x['OF3_n'] and x['worst_replica_interface_score']>0 and (x['strict_low_TM_fold_diversity'] or x['strict_low_overlap_epitope_demonstrated'])]
ranked=sorted([x for x in rows if x['worst_replica_interface_score'] is not None],key=lambda x:x['worst_replica_interface_score'],reverse=True)
best=ranked[0]
screen=[]
for name in ['sequence-screen','sequence-screen-mpnn','sequence-screen-consensus','sequence-screen-contact']:
 doc=json.loads((r/name/'novelty-summary.json').read_text())
 for x in doc['rows']:
  alerts={db:x[db]['high_similarity_alerts'] for db in ['pdb','swissprot','patent']}
  screen.append({'id':x['id'],'source':name,'alerts':alerts})
assert len(screen)==35 and len({x['id'] for x in screen})==35
noalerts=all(not v for x in screen for v in x['alerts'].values())
now=datetime.datetime.now(datetime.timezone.utc);cst=now.astimezone(datetime.timezone(datetime.timedelta(hours=8)))
summary={'stage':'complete','completed_UTC':now.isoformat(),'completed_Asia_Shanghai':cst.isoformat(),'priority':locked['priority'],'backup':locked['backup'],'prior_controls_preserved':True,'historical_hashes_checked':2300,'counts':validation['counts'],'new_backbones':12,'native_inverse_fold_sequences':24,'MPNN_proposals':56,'new_candidates_OF3_screened':23,'new_candidates_AF2_validated':validation['expected_AF2_candidates'],'public_novelty_sequences_screened':35,'public_novelty_alerts_absent':noalerts,'strict_new_fold_or_epitope_candidates':strict,'most_supported_new_by_worst_replica_ipSAE':best['id'],'ranking_is_internal_not_official':True,'new_candidates_promoted_to_priority_or_backup':[],'official_qualification':'not_assessed','experimental_binding':'not_measured','submission_status':'not_submitted'}
(r/'completion-review.json').write_text(json.dumps(summary,indent=2))
def metrics(sid,engine):
 rr=[x for x in records if x['id']==sid and x['engine']==engine]
 if not rr:return '—'
 vals=[x['binder_pair_ipSAE_10'] for x in rr]
 return f"{sum(vals)/len(vals):.3f} [{min(vals):.3f}–{max(vals):.3f}], n={len(vals)}"
display=['d20_v12_02','d20_v12_07','alt80_design_3_0','alt80_mpnn_3_0_t0_s1','alt80_consensus_01','alt80_consensus_02','alt80_consensus_03','alt80_contact_01']
table='\n'.join('| '+sid+' | '+metrics(sid,'AF2')+' | '+metrics(sid,'OF3')+' |' for sid in display)
monomers=json.loads((r/'monomer-review.json').read_text());selfs=json.loads((r/'self-association-review.json').read_text())
aux=[]
for sid in ['alt80_design_3_0','alt80_mpnn_3_0_t0_s1']:
 mm=[x for x in monomers if x['id']==sid];ss=[x for x in selfs if x['id']==sid];gg=[x['closest']['distance_ND2_to_binder_A'] for x in glyco if x['id']==sid and x['engine']=='OF3']
 aux.append(f"- {sid}：单体AF2 pLDDT "+' / '.join(f"{x['pLDDT']:.1f}" for x in mm)+"；OF3自缔合ipTM "+' / '.join(f"{x['iptm']:.3f}" for x in ss)+(f"；目标复合体OF3最近糖基化位点ND2距离 {min(gg):.2f}–{max(gg):.2f} Å。" if gg else '。'))
strict_text='本轮没有候选同时获得跨引擎界面支持并达到预设的严格低TM折叠差异或低重叠新表位要求。' if not strict else '达到内部严格多样性门槛的候选：'+', '.join(strict)+'；仍非官方合格或实验结合结论。'
counts=validation['counts']
report=f"""# TL1A V13：骨架与表位多样性探索

完成时间：{cst.strftime('%Y-%m-%d %H:%M:%S')} 北京时间。

主选仍为 d20_v12_02，备选仍为 d20_v12_07；历史对照保留，未修改其序列或结果。{strict_text} 新支线中保留最有交叉模型信号的原型作研究对照；没有将新方案升级为主选或备选。

## 本轮完成的工作

- 12个新生成骨架、24条原生逆折叠序列：96 aa不约束连接段、80 aa新表面、96 aa明确连接环，各4个骨架。
- 首批96 aa的U表示不约束，产生了两条长螺旋。改用L连接环后，4/4个新骨架实际形成四段螺旋；原结果完整保留。NPZ中的实际条件编码已核对。
- SolubleMPNN在7个新骨架上生成56条备用序列；7条进入OF3筛查，其中有信号的整段再设计补做AF2。
- 对alt80_design_3_0增加P59E、R60E、组合及R60A对照。P59E属于螺旋起始Pro改变，不能假定附近转折完全不变；R60A用于拆分整段再设计中25处变化的影响。
- 共{counts['total_new_predictions']}个新预测：AF2目标复合体{counts['AF2_complex_predictions']}、OF3目标复合体{counts['OF3_complex_predictions_including_fresh_control']}（含同种子主选对照复跑）、独立单体{counts['AF2_monomer_predictions']}、自缔合{counts['OF3_self_association_predictions']}。所有已选任务均结束，运行和输入检查通过。
- Q34E四螺旋单点方案保留在研究储备中，因父本缺乏OF3界面支持而未继续投入验证；不得将它计作已验证候选。

## 统一条件与对照

目标为完整180 aa TL1A、三聚体、一个binder。所有目标复合体使用同一份1024行真实目标MSA，binder为单序列，无模板、无设计坐标注入。AF2为Multimer v3模型1/3、seed42、6次recycle；OF3初筛seed42/43，原型及整段再设计补44/45。

80 aa和96 aa总残基数分别620和636，已通过动态长度检查。用主选序列回归，新脚本的22项数值特征与原AF2输入完全相同。主选OF3同种子复跑也复现既有置信度，PAE平均绝对差约0.01 Å；没有把新设计的低分归咎于未经证实的输入问题。

下表是binder与三份目标拷贝的最大链对ipSAE，每个预测取一次。主指标固定PAE/距离阈值10/10 Å；15/15 Å结果另存，未为提升结论而改变门槛。均值后方为观测范围，n是模型/种子数，非实验重复或置信区间。变体相对父本的比较使用相同模型或种子交集。

| 候选 | AF2 ipSAE | OF3 ipSAE |
|---|---|---|
{table}

![各模型和种子的ipSAE](../runs/TL1A/diversity-v13-20261118/plots/ipSAE-replicates.png)

## 多样性与失败原因

1. 新设计来源与全新折叠不是同一件事。alt80_design_3_0与旧家族的全局序列同一性约34%（BLOSUM62全局比对、按比对列计），但仍共享螺旋束结构特征。四螺旋请求本身也不等于通过严格低TM阈值。
2. 新表面原设热点为Q167/A168。生成结构的旧表位重叠很低，但有界面信号的复预测未保持这组热点，而回到与原表位部分重叠的区域。分析已合并三聚体对称拷贝，不能靠换链名认作新表位。
3. 多个骨架能恢复自身折叠，却没有稳定的目标界面。高binder pLDDT或较大接触/埋藏面积不能替代界面PAE、ipSAE和跨引擎姿态一致性。
4. alt80_design_3_0的AF2模型1/3存在较大姿态与置信度分歧；OF3四种子较一致，但不足以消除该分歧。局部表位叠合、完整三聚体叠合和同模型/同种子环区比较均已保存。
5. SolubleMPNN更高的序列似然不保证更好的结合预测。P59E/R60E系列、整段再设计及R60A的全部重复均保留，没有选单个最高分模型宣布提升。

## 可开发性与糖基化风险

{chr(10).join(aux)}

这些是计算代理指标，不是Tm、溶解度、单体比例或实测亲和力。原型部分姿态中R60侧链接近UniProt预测N133糖基化位点，最近约4.7 Å；原主选的最近预测位点距离约10–12 Å。整段再设计在OF3中的距离较大，但AF2支持需与上表一起判断，不能据距离单独升级。

N133/N229为此前归档的序列预测注释，比赛试剂的实际占位未确认。所有本轮复合体均为蛋白模型，没有显式糖链。现有本地OF3高层接口文档未支持蛋白–配体共价连接，本轮没有用游离NAG冒充糖基化模拟。ND2距离只表示接近程度，不是糖链碰撞判定。

35条进入原生/再设计序列检查的序列，在冻结PDB、SwissProt和两份专利补充库中{'没有' if noalerts else '存在'}超过70%同一性且查询覆盖至少80%的警报。官方冻结参考库仍未取得；不能写作官方新颖性PASS。所有序列、比对表和范围限制已保留。

## 决策和下一步

- 锁定主选d20_v12_02、备选d20_v12_07，历史对照保持。
- 本轮新支线保留为探索材料，没有宣称实验结合、官方合格或提交完成。
- 后续优先改变骨架拓扑和表面热点选择，并以复预测后的表位重叠与糖基化邻近风险筛选。当前螺旋支线少量突变已出现明显的模型间权衡，不宜只延长采样或继续追逐单模型高分。
- 官方新颖性、统一评分配置、比赛试剂糖基化信息与正式提交格式的缺口，沿用V12报告中的待核实事项。

## 文件与复核

- 本轮：runs/TL1A/diversity-v13-20261118/
- 标准AF2：runs/TL1A/af2-diversity-v13-20261118/
- OF3原始CIF、置信度和映射：runs/TL1A/of3-diversity-v13-*-20261118/
- 决策表：candidate-decisions.csv / .json；完整预测评审：independent-prediction-review.json。
- 输入与运行验收：final-data-validation.json；严格门槛：predeclared-review-criteria.json。
- 多样性/姿态：independent-fold-review.json、local-epitope-pose-review.json、alt3-paired-structure-review.json。
- 风险：glycosylation-proximity-review.json、monomer-review.json、self-association-review.json、sequence-screen系列。
- 旧归档2300个文件哈希均未变化：prior-integrity.json。新归档见SHA256SUMS及checksum-verification.json。
"""
(r/'completion-review.md').write_text(report)
formal=p/'docs/TL1A_V13骨架与表位多样性探索_2026-11-18.md';formal.write_text(report)
selection=p/'selections/TL1A/v13-20261118';selection.mkdir(parents=True,exist_ok=True)
(selection/'locked-priority-and-backup.fasta').write_text(''.join('>'+sid+'\n'+locked['sequences'][sid]+'\n' for sid in [locked['priority'],locked['backup']]))
(selection/'exploratory-family.fasta').write_text('>alt80_design_3_0 research_only_not_promoted\n'+seqs['alt80_design_3_0']+'\n')
shutil.copy2(r/'candidate-decisions.csv',selection/'candidate-decisions.csv');shutil.copy2(r/'controls.json',selection/'all-prior-controls.json')
portfolio={'priority':locked['priority'],'backup':locked['backup'],'previous_controls':locked,'new_exploratory_family':['alt80_design_3_0'],'new_priority_promotions':[],'strict_new_fold_or_epitope_candidates':strict,'official_qualification':'not_assessed','results_root':str(r)}
(selection/'portfolio.json').write_text(json.dumps(portfolio,indent=2))
(selection/'README.md').write_text('# V13 selection snapshot\n\nV12 main and backup unchanged. The new family FASTA is a research-only branch with interface/pose and glycosylation-neighborhood uncertainties, not an official-qualified or submission-ready claim. All detailed evidence is in the V13 report and runs directory. All previous controls remain unchanged.\n')
reps=r/'representatives';reps.mkdir(exist_ok=True)
for sid in ['alt80_design_3_0','alt80_mpnn_3_0_t0_s1','alt80_contact_01']:
 d=reps/sid;d.mkdir(exist_ok=True);(d/'sequence.fasta').write_text('>'+sid+'\n'+seqs[sid]+'\n');paths=[]
 for e in records:
  if e['id']!=sid:continue
  src=Path(e['folder'])/'model.pdb';dest=d/(e['engine']+'_'+e['replicate']+'.pdb')
  if not dest.exists():dest.symlink_to(src)
  paths.append({'engine':e['engine'],'replicate':e['replicate'],'PDB':str(src),'original_source':e['source'],'confidence':str(Path(e['folder'])/'confidence.json'),'ipSAE10':e['binder_pair_ipSAE_10']})
 (d/'sources.json').write_text(json.dumps(paths,indent=2))
 (d/'README.md').write_text('All available poses are retained. OF3 PDB files are coordinate adapters of the native CIFs for scoring; native CIFs, confidence and mappings remain in the source result directories. No experimental binding or official qualification claim. Inspect weak/conflicting predictions as well as stronger ones.\n')
print(json.dumps(summary,indent=2))

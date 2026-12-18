from pathlib import Path
import json,statistics as st,datetime
r=Path(__file__).resolve().parent;root=r.parent;s=json.loads((r/'screen-summary.json').read_text());g=json.loads((r/'loop-geometry-review.json').read_text())
validation=json.loads((r/'final-input-validation.json').read_text());assert validation['stage']=='passed' and validation['new_AF2_predictions']==23 and validation['new_OF3_predictions']==42
items=json.loads((r/'selection.json').read_text());summaries={x['id']:x for x in s['summary']}
checks=[]
for item in items:
 sid=item['id'];row=summaries[sid];dd=[x for x in s['OF3_matched_changes'] if x['id']==sid];gg=[x for x in g if x['id']==sid and x['engine']=='AF2']
 delta=st.mean(x['binder_pair_iPTM'] for x in dd)
 checks.append({'id':sid,'mean_matched_OF3_pair_iPTM_delta':delta,'positive_seeds':sum(x['binder_pair_iPTM']>0 for x in dd),'seed_count':len(dd),'full_AF2_models':row['AF2_count']==5,'median_loop_RMSD':row['cross_loop_RMSD_median'],'max_loop_RMSD':row['cross_loop_RMSD_max'],'CN_all_pass':all(x['loop_bad_CN_count']==0 for x in gg),'preferred_gates_pass':row['AF2_count']==5 and delta>0 and row['AF2_binder_pLDDT_min']>=80 and row['cross_loop_RMSD_median']<=1 and row['cross_loop_RMSD_max']<=1.5 and all(x['loop_bad_CN_count']==0 for x in gg)})
passing=[x for x in checks if x['preferred_gates_pass']]
lead=max(passing,key=lambda x:summaries[x['id']]['OF3_binder_pair_iPTM_mean'])['id'] if passing else 'd20_v10_05'
new=summaries.get(lead,summaries['d20_v10_05']);seeds={x['seed'] for x in s['OF3'] if x['id']==lead}
def matched(sid):
 af=[x for x in s['AF2'] if x['id']==sid];of=[x for x in s['OF3'] if x['id']==sid and x['seed'] in seeds]
 loops=[c['loop_RMSD_A'] for x in g if x['id']==sid and x['engine']=='AF2' for c in x['AF2_OF3_loop_comparisons'] if c['OF3_seed'] in seeds]
 return {'AF2_count':len(af),'OF3_count':len(of),'AF2_binder_pLDDT_mean':st.mean(x['binder_pLDDT'] for x in af),'AF2_binder_pLDDT_min':min(x['binder_pLDDT'] for x in af),'AF2_binder_pLDDT_max':max(x['binder_pLDDT'] for x in af),'OF3_pair_iPTM_mean':st.mean(x['binder_pair_iPTM'] for x in of),'OF3_loop_pLDDT_mean':st.mean(x['loop2_pLDDT'] for x in of),'OF3_binder_pLDDT_mean':st.mean(x['binder_pLDDT'] for x in of),'loop_RMSD_min':min(loops),'loop_RMSD_median':st.median(loops),'loop_RMSD_max':max(loops)}
parent=matched('d20_v10_05');chosen=matched(lead)
fresh=[x for x in s['OF3_matched_changes'] if x['id']=='d20_v11_06' and x['seed'] in [48,49]];assert len(fresh)==2
fresh_delta=st.mean(x['binder_pair_iPTM'] for x in fresh)
fresh_r=[x for x in s['OF3_matched_changes'] if x['id']=='d20_v11_07' and x['seed'] in [48,49]];assert len(fresh_r)==2
fresh_r_delta=st.mean(x['binder_pair_iPTM'] for x in fresh_r)
decision={x['id']:('优先计算候选' if x['id']==lead else '保留备选' if x['preferred_gates_pass'] else '不替换主候选：未同时通过预设条件') for x in checks}
refinements={}
for sid in ['d20_v11_05','d20_v11_06','d20_v11_07']:
 p=r/'representatives'/sid
 assert json.loads((p/'refinement-status.json').read_text())['stage']=='complete'
 z=json.loads((p/'sidechain-refinement.json').read_text());assert z['sequence_unchanged'] and z['max_CA_displacement_A']==0 and z['after']['pairs_under1_5A']==0
 refinements[sid]=z
result={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'new_AF2_predictions':23,'new_OF3_predictions':42,'new_sequence_count':7,'reused_AF2_controls':25,'reused_OF3_controls':20,'lead':lead,'paired_parent':parent,'paired_lead':chosen,'comparison_seeds':sorted(seeds),'gate_checks':checks,'candidate_summary':s['summary'],'decisions':decision,'Q_fresh_confirmation_delta':fresh_delta,'Q_fresh_confirmation':fresh,'R_fresh_confirmation_delta':fresh_r_delta,'R_fresh_confirmation':fresh_r,'refinements':refinements,'fully_qualified_candidates':0,'limitation':'Computational confidence and geometry, not experimental binding or affinity; complete contest qualification not established.'}
(r/'completion-review.json').write_text(json.dumps(result,indent=2))
lines=['# TL1A V11：界面置信度恢复与第二连接环一致性','',
f'完成 7 条局部变体、23 个新 AF2 预测、42 个新 OF3 预测。新增 OF3 含原 v10_05 的 4 个扩展对照种子。复用原有 25 个 AF2 / 20 个 OF3 控制预测；原 v8_03、v9_02、v10_02、v10_04、v10_05 序列与原始结果均未修改。','',
f'本轮优先候选：{lead}。'+('满足预先记录的置信度与环一致性优选门槛；保留 v10_05 为配对主对照。' if passing else '本轮没有新变体同时通过预设优选门槛，保留原 v10_05。'),
'',
'|相同种子配对比较|v10_05|'+lead+'|','|---|---:|---:|',
f"|AF2 binder pLDDT 均值（5 模型）|{parent['AF2_binder_pLDDT_mean']:.2f}|{chosen['AF2_binder_pLDDT_mean']:.2f}|",
f"|AF2 binder pLDDT 范围|{parent['AF2_binder_pLDDT_min']:.2f}–{parent['AF2_binder_pLDDT_max']:.2f}|{chosen['AF2_binder_pLDDT_min']:.2f}–{chosen['AF2_binder_pLDDT_max']:.2f}|",
f"|OF3 pair iPTM 均值（{len(seeds)} 种子）|{parent['OF3_pair_iPTM_mean']:.3f}|{chosen['OF3_pair_iPTM_mean']:.3f}|",
f"|OF3 binder pLDDT 均值|{parent['OF3_binder_pLDDT_mean']:.2f}|{chosen['OF3_binder_pLDDT_mean']:.2f}|",
f"|OF3 第二环 pLDDT 均值|{parent['OF3_loop_pLDDT_mean']:.2f}|{chosen['OF3_loop_pLDDT_mean']:.2f}|",
f"|AF2–OF3 环 RMSD 中位数 Å|{parent['loop_RMSD_median']:.3f}|{chosen['loop_RMSD_median']:.3f}|",
f"|AF2–OF3 环 RMSD 范围 Å|{parent['loop_RMSD_min']:.3f}–{parent['loop_RMSD_max']:.3f}|{chosen['loop_RMSD_min']:.3f}–{chosen['loop_RMSD_max']:.3f}|",
'',
'比较使用相同目标 MSA 和相同 OF3 种子集合：'+str(sorted(seeds))+'。pair iPTM 指 binder 与三条目标链中最高的一对，并非目标三聚体主导的全局 iPTM。环 RMSD 是先对齐 binder 环外残基 1–51、59–80，再比较 52–58 位的 Cα；不是结合姿态位移。',
'',
'设计过程及反例：先做环出口 E56N/E57K、螺旋起始 K61E/K62A 的配对成组回退。环出口成组回退提高 OF3 界面分数，却破坏跨模型环一致性；拆成单点后 E56N 不利，E57K 小幅改善分数但完整 5×6 比较仍未通过环门槛。继而比较同位点 E57Q 与 E57R，始终固定双 Pro、E56 及界面前半段 1–51。没有仅凭早期高分就替换主候选。','',
'|候选|相对 v10_05 变化|AF2 数|OF3 数|OF3 pair iPTM 均值|匹配种子均值差|跨模型环中位数/最大 Å|决定|',
'|---|---|---:|---:|---:|---:|---|---|']
for item in items:
 x=summaries[item['id']];c=next(q for q in checks if q['id']==item['id'])
 lines.append(f"|{item['id']}|{', '.join(item['mutations'])}|{x['AF2_count']}|{x['OF3_count']}|{x['OF3_binder_pair_iPTM_mean']:.3f}|{c['mean_matched_OF3_pair_iPTM_delta']:+.4f}|{x['cross_loop_RMSD_median']:.3f}/{x['cross_loop_RMSD_max']:.3f}|{decision[item['id']]}|")
lines+=['',
f'E57Q 与 E57R 的新增确认 seeds 48/49 配对平均 iPTM 差分别为 {fresh_delta:+.5f} 和 {fresh_r_delta:+.5f}；逐种子差见 completion-review.json。42–47 已影响后续假设选择，不把它们描述为 Q/R 的严格独立留出验证。46/47 对 E57K 是首次确认，但对后来 Q/R 属于扩展配对比较。',
'',
'优选门槛在新增结果前记录：平均 OF3 pair iPTM 高于匹配 v10_05，AF2–OF3 环中位数 ≤1 Å、最大值优选 ≤1.5 Å；完整 5 模型 binder pLDDT ≥80，并复核环 C–N 1.15–1.50 Å。未因 E57K 早期看似改善而放宽门槛。这是内部计算筛选条件，不是赛事官方资格或实验有效性标准。',
'',
'原 v10_05 四种子报告的环 RMSD <1 Å 不能外推到所有种子；本轮扩展采样后对照也出现更大的环差异。比较表严格使用相同种子数，旧阶段报告保存在 checkpoint-after-E57K 供追溯。',
'',
'输入与执行：真实目标 MSA 1024 行，目标 164 aa×3、binder 80 aa；binder 仅 query，无捏造同源配对。AF2 原生 ColabFold 1.5.5 / alphafold-colabfold 2.3.6 Multimer-v3，seed42、6 recycles，无模板、无初始坐标、无 dropout。初筛模型1/3，完整验证模型1–5。OF3 全部采用同一目标 MSA。SHA256：'+validation['target_MSA_sha256']+'。',
'',
'v11_05 的 AF2 两个模型分块在两张 L4 上隔离执行，合并前所有输入特征数组逐项完全一致、模型编号互斥；源输出保留，见 chunk-merge.json。Q/R 直接按 1–5 完整运行。本轮未遇到 AF2/OF3 推理失败，完整性校验见 final-input-validation.json。',
'',
'结构输出：representatives 内保存固定 model_1 的原始标准化链名副本、只精修侧链的复合物 PDB、序列及来源。精修消除 <1.5 Å 跨链重原子侧链碰撞，序列不变、Cα 位移为零。原 AF2 链 B/C/D/E 导出为 A/B/C/D，binder 为 D。原始结构和置信度均保留，精修未用于回灌预测，Rosetta 能量不是亲和力。',
'',
'文件入口：candidate-summary.csv（汇总）、AF2-decision-table.csv / OF3-decision-table.csv（逐模型）、loop-geometry-review.json / OF3-loop-convergence.json（环几何）、interface-retention.json（配对结合位置与接触）、candidates-and-controls.fasta（序列）、completion-review.json（决策）、final-input-validation.json（审计）。原始 AF2 在相邻 af2-standard-msa-v11-20261118，OF3 在相邻 of3-design2_0-interface-v11* 目录。',
'',
'结论范围：这里只评价计算置信度和结构一致性。没有证明实验结合或更高亲和力，完整可开发性、专利新颖性和赛事资格还需另外验证，不标记 fully_qualified。后续应以通过双目标门槛的候选与 v10_05 配对推进，并保留原 v8_03/v9_02 对照。']
iface=[x for x in json.loads((r/'interface-retention.json').read_text()) if x['id']==lead]
if iface:
 poses=[x['symmetry_alignment_min_interface_RMSD']['interface_1_51_RMSD_A'] for x in iface]
 jac=[x['target_residue_Jaccard_union_over_homomer'] for x in iface]
 lines.insert(-2,f"优先候选的配对界面复核：目标三聚体对称性校正后，界面前半段 Cα RMSD {min(poses):.3f}–{max(poses):.3f} Å，目标接触残基集合 Jaccard {min(jac):.3f}–{max(jac):.3f}。支持预测结合位置保留，不是实验表位证据。")
(r/'completion-review.md').write_text('\n'.join(lines)+'\n')
docs=root.parent.parent/'docs';(docs/'TL1A_V11界面置信度恢复与环一致性复核_2026-11-18.md').write_text('\n'.join(lines)+'\n\n共享结果目录：'+str(r)+'\n')
(r/'screening-decisions.json').write_text(json.dumps({'time':result['time'],'provisional':False,'lead':lead,'checks':checks,'decisions':decision},indent=2))
(r/'status.json').write_text(json.dumps({'stage':'complete','time':result['time'],'new_AF2_predictions':23,'new_OF3_predictions':42,'lead':lead,'fully_qualified_candidates':0,'report':str(r/'completion-review.md')},indent=2))
print(json.dumps({'lead':lead,'paired_parent':parent,'paired_lead':chosen,'fresh_Q_delta':fresh_delta,'passing':[x['id'] for x in passing]}))

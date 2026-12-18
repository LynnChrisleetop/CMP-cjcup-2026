from pathlib import Path
import json,statistics as st,datetime
r=Path(__file__).resolve().parent;root=r.parent
s=json.loads((r/'screen-summary.json').read_text());rows={x['id']:x for x in s['summary']};new=rows['d20_v11_05'];parent=rows['d20_v10_05']
assert new['AF2_count']==5 and new['OF3_count']==6 and parent['OF3_count']==6
v=json.loads((r/'final-input-validation.json').read_text());assert v['stage']=='passed'
geo=json.loads((r/'loop-geometry-review.json').read_text());g=[x for x in geo if x['id']=='d20_v11_05' and x['engine']=='AF2']
deltas=[x for x in s['OF3_matched_changes'] if x['id']=='d20_v11_05'];assert len(deltas)==6
all_delta=st.mean(x['binder_pair_iPTM'] for x in deltas)
selection_delta=st.mean(x['binder_pair_iPTM'] for x in deltas if x['seed']<46)
holdout_delta=st.mean(x['binder_pair_iPTM'] for x in deltas if x['seed']>=46)
geometry_ok=all(x['loop_bad_CN_count']==0 for x in g)
passes=all_delta>0 and new['cross_loop_RMSD_median']<=1 and new['cross_loop_RMSD_max']<=1.5 and new['AF2_binder_pLDDT_min']>=80 and geometry_ok
lead='d20_v11_05' if passes else 'd20_v10_05'
interface=[x for x in json.loads((r/'interface-retention.json').read_text()) if x['id']=='d20_v11_05'];assert len(interface)==6
refine=json.loads((r/'representatives/d20_v11_05/sidechain-refinement.json').read_text())
assert refine['sequence_unchanged'] and refine['max_CA_displacement_A']==0 and refine['after']['pairs_under1_5A']==0
decisions={'d20_v11_01':'Reject expansion: OF3 gain sacrifices loop convergence','d20_v11_02':'Keep as ablation only: loop retained, no OF3 gain','d20_v11_03':'Reject: OF3 confidence and loop agreement worse','d20_v11_04':'Reject: E56N lowers OF3 confidence and loop agreement','d20_v11_05':'Priority incremental computational lead; retain v10_05 as paired control' if passes else 'Keep as exploratory variant; does not meet all predeclared preferred gates'}
result={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'new_AF2_predictions':13,'new_OF3_predictions':24,'reused_AF2_control_predictions':25,'reused_OF3_control_predictions':20,'lead':lead,'candidate':'d20_v11_05','passes_predeclared_preferred_gates':passes,'mean_OF3_pair_iPTM_delta_all6':all_delta,'mean_OF3_pair_iPTM_delta_selection4':selection_delta,'mean_OF3_pair_iPTM_delta_holdout2':holdout_delta,'positive_OF3_seeds':sum(x['binder_pair_iPTM']>0 for x in deltas),'matched_OF3_deltas':deltas,'candidate_summary':s['summary'],'decisions':decisions,'loop_CN_checks_pass_all5_AF2':geometry_ok,'representative_refinement':refine,'fully_qualified_candidates':0,'limitation':'Small computational confidence improvement, not recovery to v8/v9 OF3 confidence and not experimental affinity evidence.'}
(r/'completion-review.json').write_text(json.dumps(result,indent=2))
label='作为后续优先的增量计算候选，v10_05 保留为配对主对照' if passes else '保留为探索性备选，尚不足以替换 v10_05'
lines=['# TL1A V11：保持双 Pro 环构象的界面置信度优化','',
f'本轮完成 5 条新序列、13 个新 AF2 预测、24 个新 OF3 预测。新增 OF3 中含原 v10_05 的两个配对确认种子。旧 v8_03、v9_02、v10_02、v10_04、v10_05 原序列和原始结果均未修改，复用 25 个 AF2 与 20 个 OF3 控制预测。',
'',
f'结论：v11_05 = v10_05 + E57K，{label}。保留 P54/P55 和 E56，仅回退第 57 位。优势是小幅、部分恢复 OF3 置信度；没有恢复到 v8/v9 早期对照水平，也没有证明实验结合或完成全部赛事资格筛选。','',
'|配对比较|v10_05|v11_05|','|---|---:|---:|',
f"|AF2 binder pLDDT 均值，5 模型|{parent['AF2_binder_pLDDT_mean']:.2f}|{new['AF2_binder_pLDDT_mean']:.2f}|",
f"|AF2 binder pLDDT 范围|{parent['AF2_binder_pLDDT_min']:.2f}–{parent['AF2_binder_pLDDT_max']:.2f}|{new['AF2_binder_pLDDT_min']:.2f}–{new['AF2_binder_pLDDT_max']:.2f}|",
f"|AF2 pair iPTM 均值，5 模型|{parent['AF2_binder_pair_iPTM_mean']:.3f}|{new['AF2_binder_pair_iPTM_mean']:.3f}|",
f"|OF3 pair iPTM 均值，同 6 种子|{parent['OF3_binder_pair_iPTM_mean']:.3f}|{new['OF3_binder_pair_iPTM_mean']:.3f}|",
f"|OF3 binder pLDDT 均值，6 种子|{parent['OF3_binder_pLDDT_mean']:.2f}|{new['OF3_binder_pLDDT_mean']:.2f}|",
f"|OF3 环 pLDDT 均值，6 种子|{parent['OF3_loop2_pLDDT_mean']:.2f}|{new['OF3_loop2_pLDDT_mean']:.2f}|",
f"|AF2–OF3 环 RMSD 中位数 Å，5×6 比较|{parent['cross_loop_RMSD_median']:.3f}|{new['cross_loop_RMSD_median']:.3f}|",
f"|AF2–OF3 环 RMSD 范围 Å|{parent['cross_loop_RMSD_min']:.3f}–{parent['cross_loop_RMSD_max']:.3f}|{new['cross_loop_RMSD_min']:.3f}–{new['cross_loop_RMSD_max']:.3f}|",
'',
f"配对 OF3 界面 iPTM：筛选 seeds 42–45 的平均差值 {selection_delta:+.5f}；未参与选突变的 seeds 46–47 平均差值 {holdout_delta:+.5f}；全部六种子均值差 {all_delta:+.5f}，其中 {result['positive_OF3_seeds']}/6 提高。seed 46 略降，不能宣称每个种子都改善。初始四种子绝对均值约 0.685→0.696；加入新种子后双方绝对均值降低，应该比较相同种子集合，不能拿新六种子均值直接对比旧四种子均值。",
'',
'本轮最初为 2×2 成组回退：环出口 E56N/E57K、第三螺旋起始 K61E/K62A，以及组合回退，双 Pro 与界面前半段 1–51 固定。发现成组环回退提高 OF3 分数却使环构象不一致，随后拆成 E56N 和 E57K 单点。E56N 单点不利；E57K 保留了更好的两项目标平衡。这是模型证据支持的局部选择，不是盐桥或亲和力机制的实验证明。','',
'|候选|相对 v10_05 的变化|AF2 模型数|OF3 种子数|OF3 pair iPTM 均值|跨模型环 RMSD 中位数 Å|结论|',
'|---|---|---:|---:|---:|---:|---|']
items=json.loads((r/'selection.json').read_text())
for item in items:
 x=rows[item['id']]
 lines.append(f"|{item['id']}|{', '.join(item['mutations'])}|{x['AF2_count']}|{x['OF3_count']}|{x['OF3_binder_pair_iPTM_mean']:.3f}|{x['cross_loop_RMSD_median']:.3f}|{decisions[item['id']]}|")
poses=[x['symmetry_alignment_min_interface_RMSD']['interface_1_51_RMSD_A'] for x in interface]
jacc=[x['target_residue_Jaccard_union_over_homomer'] for x in interface]
lines+=['',
f"v11_05 对同种子 v10_05：考虑目标三聚体对称性后，binder 界面前半段 Cα RMSD {min(poses):.3f}–{max(poses):.3f} Å，预测目标接触残基集合 Jaccard {min(jacc):.3f}–{max(jacc):.3f}。总体预测位置保留；接触集合按 4.5 Å 重原子距离定义，不能当作实验表位。环 RMSD 则先对齐 binder 环外残基 1–51、59–80，再比较 52–58 位。",
'',
'对照扩展的边界：v10_05 旧报告的跨模型环差异 <1 Å 来自四个种子。本轮增加 46/47 后，对照最大差异扩大；这是新采样结果，不应继续把旧四种子结论描述为所有随机种子都成立。',
'',
f"验证门槛：预先记录平均 OF3 pair iPTM 优于 v10_05、跨引擎环中位数 ≤1 Å，优选最大值 ≤1.5 Å；并检查 AF2 binder pLDDT ≥80 和环连接几何。v11_05 是否满足这些优选条件：{passes}。五个 AF2 的局部 C–N 1.15–1.50 Å 检查是否均通过：{geometry_ok}。该门槛是本轮内部筛选条件，不是赛事官方合格标准。",
'',
'参数：与对照相同的标准目标 MSA（1024 输入行）；目标 164 aa×3，binder 80 aa，binder 仅 query。AF2 使用原生 ColabFold 1.5.5 / alphafold-colabfold 2.3.6 Multimer-v3；seed 42、6 recycles，无模板、无初始坐标、无 dropout。初筛模型 1/3，优先候选补齐 1–5。OF3 初筛 seeds 42–45，优先候选与原 v10_05 追加配对 46/47。目标 MSA SHA256：'+v['target_MSA_sha256']+'。',
'',
'为使用两张 L4，v11_05 的 AF2 1/3 与 2/4/5 在隔离输出目录执行；合并前逐项确认全部输入特征数组完全一致、模型编号互斥、种子与 recycle 相同。两套源结果均保留，chunk-merge.json 记录合并审计。没有改变模型参数来获得分数提升，也没有把局部精修坐标输入预测器。',
'',
'运行及结构处理：本轮未遇到 AF2/OF3 推理失败。v11_05 的固定 model_1 代表结构有一个 <1.5 Å 跨链侧链重原子碰撞；只优化侧链后消除，序列不变，所有 Cα 位移为零。原始预测完整保留，精修不改变原始置信度，也不是独立结合验证。原 AF2 链 B/C/D/E 的派生导出标准化为 A/B/C/D，binder 为 D。',
'',
'结果入口：candidate-summary.csv、AF2-decision-table.csv、OF3-decision-table.csv、loop-geometry-review.json、OF3-loop-convergence.json、interface-retention.json、completion-review.json、final-input-validation.json。代表结构在 representatives/d20_v11_05，序列见 candidates-and-controls.fasta。',
'',
'后续优先方向：保留 E56 和双 Pro 骨架约束，v11_05 与 v10_05 并行作为起点。若继续追求更明显的 OF3 界面置信度恢复，应依据接触位置与局部结构重新选择小范围界面/支撑位点，避免重复成组回退或单纯延长计算。当前只支持小幅计算改进，实验结合、可开发性及完整新颖性/赛事资格仍需另行验证。']
text='\n'.join(lines)+'\n';(r/'completion-review.md').write_text(text)
docs=root.parent.parent/'docs';(docs/'TL1A_V11界面置信度恢复与环一致性复核_2026-11-18.md').write_text(text+'\n完整共享路径：'+str(r)+'\n')
(r/'screening-decisions.json').write_text(json.dumps({'time':result['time'],'provisional':False,'decisions':decisions,'lead':lead},indent=2))
(r/'status.json').write_text(json.dumps({'stage':'complete','time':result['time'],'new_AF2_predictions':13,'new_OF3_predictions':24,'lead':lead,'fully_qualified_candidates':0,'report':str(r/'completion-review.md')},indent=2))
print(json.dumps({'lead':lead,'preferred_gates_pass':passes,'AF2_range':[new['AF2_binder_pLDDT_min'],new['AF2_binder_pLDDT_max']],'OF3_parent_candidate':[parent['OF3_binder_pair_iPTM_mean'],new['OF3_binder_pair_iPTM_mean']],'cross_loop_range':[new['cross_loop_RMSD_min'],new['cross_loop_RMSD_max']],'holdout_delta':holdout_delta}))

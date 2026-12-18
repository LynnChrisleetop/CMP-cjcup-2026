# 两赛道候选迭代

## TL1A
用两个原 alt80 ESMFold2 构象的原子距离、溶剂暴露和 N133 嫁接模型选择小改动。R60 临近 N133 糖链，同时参与靶点界面，用同电荷 Lys 测试侧链几何。L78 暴露且远离靶点，用 Gln 测试降低序列疏水性。L78Q 单突变作为局部骨架对照。原 alt80 与两条原主备均保留。

- TL1A 默认 ESMFold2 双突变结果：[{'seed': 46, 'ref_score': 0.542142, 'variant_score': 0.554744, 'pose_RMSD_A': 0.10960712601624883, 'contact_jaccard': 0.9672131147540983, 'N133_explicit': {'clear': True, 'minimum_A': 7.504877134179544}, 'contact_PAE_A': 2.894490957260132}, {'seed': 47, 'ref_score': 0.569235, 'variant_score': 0.580495, 'pose_RMSD_A': 0.2751416987274915, 'contact_jaccard': 0.9821428571428571, 'N133_explicit': {'clear': True, 'minimum_A': 7.232052382166058}, 'contact_PAE_A': 2.6835405826568604}]。
- GRAVY、instability index 与电荷代理：{'parent': {'GRAVY': -0.7125000000000002, 'instability_proxy': 62.730124999999994, 'charge7_4': -3.337648378150604}, 'variant': {'GRAVY': -0.7962500000000002, 'instability_proxy': 68.487625, 'charge7_4': -3.3401288525845167}}。
- 固定骨架局部重排对照记录数：6。见 TL1A/local-46.json 与 local-47.json，视完成情况。Rosetta 能量和序列指标只用于相对筛查。

## IL‑7Rα
BoltzGen 用独立 76 aa 骨架、无指定三螺旋模板，生成两套骨架四条序列。局部几何：[('il7_ind76_design_0_0', 0), ('il7_ind76_design_0_1', 0), ('il7_ind76_design_1_0', 612), ('il7_ind76_design_1_1', 612)]。保留 shared_face_03 原对照。新骨架设计阶段用原经核对的 3DI3 观测构建；复评用完整野生型 219 aa 靶点。
- 默认 ESMFold2 与历史同种子对照：[{'seed': 46, 'id': 'il7_ind76_design_0_0', 'ipSAE10': 0.01107, 'parent': 0.011584, 'binder_fold_RMSD_A': 2.5617398360939507, 'pose_RMSD_A': 48.071426928947055, 'epitope': [140, 164, 181, 182, 183, 184, 185, 187, 188, 189, 190, 191, 193, 194], 'N182_ND2_A': 5.246446725382545}, {'seed': 47, 'id': 'il7_ind76_design_0_0', 'ipSAE10': 0.0, 'parent': 0.148362, 'binder_fold_RMSD_A': 1.9028515254289349, 'pose_RMSD_A': 46.90903144271855, 'epitope': [140, 164, 181, 182, 183, 184, 185, 187, 188, 189, 190, 191, 193, 194], 'N182_ND2_A': 5.382359846457144}]。

两赛道默认复评固定种子 46/47，标准靶点 MSA、无模板、binder 无同源 MSA。所有升降分均属本地指标。

## ipSAE2
历史排名使用 Dunbrack 原版 ipsae.py v4。新引入 ipSAE2 0.1.11，commit fe560f4c2461eeb91aebded61ac8c1e83b264f60，单独重算 8 个归档模型。默认逐链最高 ipSAE 与原 ipSAE10 数值逐项一致。TL1A alt80 的 A+B+C 对 D 合组值 0.648285/0.673223，原逐链值 0.542142/0.569235。合组用于三聚体界面诊断，原排序口径继续保留。完整方向及链映射见 ipsae2/comparison.json。

两赛道均未上传或提交。

## 决定
保留 alt80 原序列与原草稿。双突变列为下一轮复核候选，两个同种子姿态都保持、N133 代表构象更远，但局部固定骨架能量变化不利且不稳定指数上升。L78Q 单突变本轮只做局部固定骨架对照。IL-7Rα 独立骨架未晋级，两种子低分且偏离设计约 47–48 Å，接触靠近 N182。shared_face_03 仍作为原草稿及对照。

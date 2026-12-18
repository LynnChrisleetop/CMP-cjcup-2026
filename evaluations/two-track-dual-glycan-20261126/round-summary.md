# 长江杯双赛道独立骨架与双糖链复核

## 路线结果

- IL7RA/boltz-contrast，完整复评观测 0 项，留出通过 0 条。
  {"stage": "stopped_at_geometry", "raw_backbones": 2, "geometry_pass_backbone_families": 0, "generated_sequences": 0, "passed_sequence_dedup": 0, "representatives_sent_for_monomer": 0, "wall_s": 117.5418263040483, "paired_arms": ["no_exclusion", "exclude_n151_n182_neighborhood"], "home_N182_min_distance_A": {"no_exclusion": 15.367221782974946, "exclude_n151_n182_neighborhood": 19.110248235676305}, "full_screened": 0, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {"insufficient_backbone_interface": 2, "glycan_attachment_proximity": 1, "observed_N151_sugar_overlap": 1, "surface_not_maintained_across_conformers": 1}}
- IL7RA/route-a，完整复评观测 0 项，留出通过 0 条。
  {"raw_backbones": 2, "geometry_pass_backbone_families": 0, "generated_sequences": 0, "passed_sequence_dedup": 0, "representatives_sent_for_monomer": 0, "stage": "stopped_at_geometry", "full_screened": 0, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {"insufficient_distributed_anchor_contacts": 2, "insufficient_backbone_interface": 2, "known_footprint": 1, "glycan_attachment_proximity": 2, "surface_not_maintained_across_conformers": 2, "observed_N49_sugar_overlap": 1}}
- IL7RA/route-b，完整复评观测 0 项，留出通过 0 条。
  {"raw_backbones": 2, "geometry_pass_backbone_families": 0, "generated_sequences": 0, "passed_sequence_dedup": 0, "representatives_sent_for_monomer": 0, "stage": "stopped_at_geometry", "full_screened": 0, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {"insufficient_distributed_anchor_contacts": 2, "insufficient_backbone_interface": 2, "glycan_attachment_proximity": 1, "observed_N151_sugar_overlap": 1, "surface_not_maintained_across_conformers": 2}}
- TL1A/alternate，完整复评观测 0 项，留出通过 0 条。
  {"generated": 4, "geometry_pass": 0, "geometry_families": 0, "selected": 0}
- TL1A/fixed-backbone，完整复评观测 1 项，留出通过 0 条。
  - tl_dualmotif69_2_archived_variant1 seed 69，最佳链对配对分差 +0.1185，姿态 RMSD 5.65 Å。
- TL1A/tail-contrast，完整复评观测 3 项，留出通过 1 条。
  - tl_dualmotif69_2_variant1_tail72 seed 72，最佳链对配对分差 +0.1444，姿态 RMSD 0.76 Å。
  - tl_dualmotif69_2_variant1_tail72 seed 73，最佳链对配对分差 +0.0455，姿态 RMSD 2.50 Å。
  - tl_dualmotif69_2_variant1_tail72 seed 74，最佳链对配对分差 -0.0154，姿态 RMSD 1.15 Å。

## 共同证据

- 新颖性复核覆盖 TL1A 5 条和 IL‑7Rα 4 条基线草稿。逐序列依据和覆盖缺口见 evidence/novelty-coverage.tsv。
- IL‑7Rα 双糖链及受体构象审计见 IL7RA/baseline-glycan-audit.json 和各路线的 surface-audit.json。
- TL1A 原子表面疏水斑块复查见 TL1A/atomic-patch-audit.json。末端对照的糖位点、标签和性质检查随路线保存。

## 草稿与登记

- TL1A 6 条，新增 1 条。submissions/TL1A/20261126_v10
- IL7RA 4 条，新增 0 条。submissions/IL7RA/20261126_v10
- 中央登记新增 7 条候选记录、7 条复评记录。
- 官方评分和新颖性待确认，两赛道均未上传或提交。

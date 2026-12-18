# 长江杯双赛道表面改良与接近方向复核

## 路线结果

- TL1A/property-pair，队列阶段墙钟 937 秒（含输入准备与分析）。
- IL7RA/paired，队列阶段墙钟 151 秒（含输入准备与分析）。
- IL7RA/pose-followup，队列阶段墙钟 171 秒（含输入准备与分析）。
- IL7RA/fixed-new-footprint，完整复评观测 1 项，留出通过 0 条。
  {"stage": "fixed_pose_experimental_arm", "raw_backbones": 0, "reused_cpu_pose_backbones": 1, "geometry_pass_backbone_families": 1, "generated_sequences": 4, "passed_sequence_dedup": 4, "representatives_sent_for_monomer": 1, "full_screened": 1, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {}}
  - il7ra_fixed75_scan002_1 seed 75，最佳链对配对分差 -0.7091，姿态 RMSD 63.34 Å。
- IL7RA/fixed-tangent，完整复评观测 1 项，留出通过 0 条。
  {"stage": "fixed_pose_experimental_arm", "raw_backbones": 0, "reused_cpu_pose_backbones": 1, "geometry_pass_backbone_families": 1, "generated_sequences": 4, "passed_sequence_dedup": 4, "representatives_sent_for_monomer": 1, "full_screened": 1, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {}}
  - il7ra_fixed75_scan000_3 seed 75，最佳链对配对分差 -0.7075，姿态 RMSD 58.56 Å。
- IL7RA/new-footprint，完整复评观测 0 项，留出通过 0 条。
  {"raw_backbones": 2, "geometry_pass_backbone_families": 0, "generated_sequences": 0, "passed_sequence_dedup": 0, "representatives_sent_for_monomer": 0, "stage": "stopped_at_geometry", "full_screened": 0, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {"insufficient_backbone_interface": 1, "whole_binder_approach_not_recovered": 2, "glycan_attachment_proximity": 1, "surface_not_maintained_across_conformers": 1}}
- IL7RA/tangent，完整复评观测 0 项，留出通过 0 条。
  {"raw_backbones": 2, "geometry_pass_backbone_families": 0, "generated_sequences": 0, "passed_sequence_dedup": 0, "representatives_sent_for_monomer": 0, "stage": "stopped_at_geometry", "full_screened": 0, "full_holdout_candidate_count": 0, "robust_alternate_for_property": 0, "geometry_rejection_counts": {"insufficient_distributed_anchor_contacts": 1, "insufficient_backbone_interface": 2, "glycan_attachment_proximity": 1, "observed_N151_sugar_overlap": 2, "whole_binder_approach_not_recovered": 2, "surface_not_maintained_across_conformers": 2}}
- TL1A/property-pair，完整复评观测 2 项，留出通过 0 条。
  - tl_tail72_patch_i47v seed 75，最佳链对配对分差 -0.0009，姿态 RMSD 1.45 Å。
  - tl_tail72_patch_l64v seed 75，最佳链对配对分差 -0.0350，姿态 RMSD 1.51 Å。

## 共同证据

- 新颖性复核覆盖 TL1A 6 条和 IL‑7Rα 4 条基线草稿。逐序列依据和覆盖缺口见 evidence/novelty-coverage.tsv。
- IL‑7Rα 双糖链及受体构象审计见 IL7RA/whole-binder-audit.json 和各路线的 surface-audit.json。
- TL1A 原子表面疏水斑块复查见 TL1A/position-audit.json。固定骨架改型的性质检查随路线保存。

## 草稿与登记

- TL1A 6 条，新增 0 条。submissions/TL1A/20261126_v11
- IL7RA 4 条，新增 0 条。submissions/IL7RA/20261126_v11
- 中央登记新增 10 条候选记录、7 条复评记录。
- 官方评分和新颖性待确认，两赛道均未上传或提交。

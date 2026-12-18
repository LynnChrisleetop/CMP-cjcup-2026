
from pathlib import Path
import json,os,shutil,subprocess,hashlib
r=Path(__file__).resolve().parent;b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116');t=b/'opt/cjcup-toolkit-v14';artifact=r/'artifacts'
verification=json.loads((r/'artifact-verification.json').read_text());assert not verification['errors'] and verification['files_checked']==186
weight=artifact/'weights/rfd3_full.ckpt';assert weight.stat().st_size==2690316669
dest=t/'checkpoints/rfd3_full.ckpt'
if not dest.exists():
 try:os.link(weight,dest)
 except OSError:shutil.copy2(weight,dest)
else:
 h=hashlib.sha256(dest.read_bytes()).hexdigest();assert h=='9b3f85923e0d51e9453e15cdd2f8c666e7ce096a60577f57d11bbc54ae6d67c1'
old=t/'checkpoints/rfd3_latest.ckpt'
if not old.is_symlink():
 assert old.stat().st_size==119422693
 invalid=r/'invalid-downloads';invalid.mkdir(exist_ok=True);old.rename(invalid/'rfd3_latest.truncated.ckpt')
 old.symlink_to(dest)
initial=r/'rfd3-checkpoint.initial-invalid.json'
if not initial.exists():shutil.copy2(r/'rfd3-checkpoint.json',initial)
info=json.loads((artifact/'rfd3-weight-verified.json').read_text())
info.update(path=str(dest),default_alias=str(old),source_archive=str(weight),initial_invalid_backup=str(r/'invalid-downloads/rfd3_latest.truncated.ckpt'))
(r/'rfd3-checkpoint.json').write_text(json.dumps(info,indent=2));(r/'rfd3-checkpoint-verified.json').write_text(json.dumps(info,indent=2))
# Geometry comparison uses already audited, serialized coordinates from the full ESM run.
for src in (artifact/'panel-full/ipsae-new/ESMFold2').glob('*/model.pdb'):
 dst=r/'ipsae-new/ESMFold2'/src.parent.name/'model.pdb';dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
subprocess.run([str(b/'opt/boltzgen-v6-env/bin/python'),str(r/'compare_new_poses.py')],stdout=(r/'pose-comparison.log').open('w'),check=True)
subprocess.run(['python3',str(r/'build_report.py')],check=True)
div=json.loads((r/'rfd3-diversity-audit.json').read_text());geo=json.loads((r/'rfd3-geometry-summary.json').read_text())
assert len(geo)==2 and all(x['admission']=='pass_geometry_only' and x['new_sequences']==2 for x in geo)
extra=[
'## 本轮结论与下一步优先级','',
'1. RFdiffusion3 两条 80 aa 骨架均完成生成和初步几何检查，靶标 CA RMSD 约 0.06–0.09 Å；未见小于 1.8 Å 的跨链骨架原子对。旧表位骨架最小骨架原子距离 1.92 Å，仍需严格全原子复核，不能视为无碰撞定论。',
'2. 两条都是以 β 折叠为主的新骨架，分别含 40、43 个 pydssp β 残基，与当前三螺旋主选不同。新表位骨架的 5 Å 接触位点为 TL1A UniProt 163–170，在此生成姿态与主选 OF3 seed42 参考姿态之间无重叠。它不是实验表位结论，重新折叠后必须重新核对。',
'3. 两条骨架各生成两条互不重复的 80 aa SolubleMPNN 序列，共四条。序列、来源结构和标准目标 MSA 清单位于 next-validation/。它们尚未经过 AF2/OF3、可开发性及新颖性筛选，未晋升为合格候选。',
'4. ESMFold2 加强复核（20 loops/200 steps）中，alt80_design_3_0 的 ipSAE10 为 0.570865，binder pLDDT 88.79；与短参数的 0.555169 接近。两条主备选的 ipSAE10 都为 0。这只是同一种子不同强度的复核，不是独立多种子统计。',
'5. Mol-1 三条候选 ipSAE10 均低（0.0107–0.0187），与 AF2/OF3 及 ESMFold2 的支持度存在分歧。主备选继续保留为对照，不因一个模型换位，也不把旧高分当作已验证命中。应增加有实验依据的正对照和多种子复核，优先验证新表位 β 骨架与 alt80_design_3_0。',
'6. 已证明的收益是新的骨架/表位探索路线和更多独立复核信息；尚未证明命中率或实验结合性能提高。','',
'## 归档验收','',
f"A100 作业：2123084397237252096；checkpoint：{verification['checkpoint_id']}。已取回并通过 SHA256/长度校验的文件：{verification['files_checked']}，总字节：{verification['bytes_checked']}；COMPLETE 标记存在。完整权重已接入共享工具目录，残缺下载保留在 invalid-downloads/ 并明确标记无效。",
'']
with (r/'REPORT.md').open('a') as f:f.write('\n'+'\n'.join(extra))
(r/'README.md').write_text('# V14 工具接入与小面板验收\n\n已完成工具接入、Mol-1 三例、ESMFold2 三例短参数与三例加强复核、RFdiffusion3 两骨架及四条 SolubleMPNN 序列生成。原始产物和完整权重已归档回共享目录并通过校验。\n\n详见 [REPORT.md](REPORT.md)、[engine-comparison.json](engine-comparison.json)、[rfd3-diversity-audit.json](rfd3-diversity-audit.json) 和 [next-validation/manifest.json](next-validation/manifest.json)。新序列尚未通过 AF2/OF3 等完整筛选，主备选与历史对照未改动。\n')
(t/'README.md').write_text('# 长江杯 V14 工具目录\n\n运行验收及完整记录：'+str(r/'REPORT.md')+'\n\n- modern-reuse-env：torch 2.11.0+cu128 / esm 3.4.3 / transformers 5.21.0 / rc-foundry 1.0.0 / atomworks 3.0.1 / biotite 1.6.0。\n- Foundry / RFdiffusion3：已在 A100 完成两骨架推理。权重 checkpoints/rfd3_full.ckpt；rfd3_latest.ckpt 为同一完整权重的别名。\n- ProteinMPNN：官方源码和 soluble_model_weights，CPU CLI 验收通过。\n- ESMFold2、RFdiffusionMPNN_APP：内部源码固定版本。ESMFold2 多链 MSA 接入使用本轮 run_esm_panel.py 和官方 EsmFold2HFAdapter；A100 模型资源 pyg-prompteina-esmfold2-full:1。\n- RFdiffusion：v1 官方源码已拉取，独立运行环境尚未验收。\n- Mol-1 复用 /pyg-vepfs/public/qlw/Nuclease-bench/mol1_20261118；不要改原 benchmark。\n\n不覆盖本轮输出；新实验使用新的 runs 目录。具体版本和参数见报告及 runtime-constraints.txt。\n')
(r/'a100-pipeline-status.json').write_text(json.dumps({'stage':'complete','artifact_verified':True,'new_qualified_candidates':0,'new_unvalidated_sequences':4}))
print('finalized report, tool index and valid shared weights')

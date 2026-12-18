
import csv,hashlib,json,subprocess,shutil,sys
from pathlib import Path
r=Path(__file__).resolve().parent
old=r.parent/'esmfold2-calibration-20261120'
p=r.parents[2]
sid='alt80_design_3_0'
subprocess.run([sys.executable,str(r/'review_poses.py')],check=True)
pose=json.loads((r/'pose-review.json').read_text())
g=json.loads((r/'decision-criteria.json').read_text())
rows=pose['alt80']
assert [x['seed'] for x in rows]==g['seed_panel']
dev=next(x for x in json.loads((r/'developability.json').read_text())['rows'] if x['id']==sid)
nov=next(x for x in json.loads((r/'sequence-screen/novelty-summary.json').read_text())['rows'] if x['id']==sid)
count=sum(x['seed_gate_pass'] for x in rows)
pose_count=sum(x['ipSAE']['10']>=g['minimum_ipSAE10'] and x['binder_pose_CA_RMSD_A']<=g['maximum_target_aligned_binder_CA_RMSD_A'] and x['contact_Jaccard']>=g['minimum_symmetry_mapped_contact_Jaccard'] for x in rows)
novelty=not any(nov[k]['high_similarity_alerts'] for k in ['pdb','swissprot','patent'])
seq_ok=dev['standard_AA_only'] and 40<=dev['length']<=100 and not dev['N_glyco_sequons_1based']
passed=count>=g['consistent_with_seed42_required_including_seed42'] and novelty and seq_ok
decision=dict(pose_and_interface_consistent_seeds=pose_count,consistent_seeds=count,total_seeds=len(rows),local_novelty_clear=novelty,sequence_proxy_screen=seq_ok,alt80_add_to_draft=passed,official_novelty='unverified',development_flags={'instability_index_proxy':dev['instability_index_proxy'],'hydrophobic_SASA_fraction':dev['hydrophobic_SASA_fraction'],'local_hydrophobic_patch_SASA_A2':dev['local_hydrophobic_patch_SASA_A2']})
if passed:
    previous=p/'submissions/TL1A/20261121_v01'
    dest=p/'submissions/TL1A/20261121_v02'
    stage=dest.with_name(dest.name+'.staging')
    if not dest.exists():
        stage.mkdir(exist_ok=True)
        seqs=json.loads((r/'sequences.json').read_text())
        with (previous/'sequences.csv').open(newline='') as f: orig=list(csv.DictReader(f))
        assert len(orig)==2 and all(seqs[x['name']]==x['sequence'] for x in orig)
        with (stage/'sequences.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['name','sequence'])
            w.writeheader()
            w.writerows(orig+[{'name':sid,'sequence':seqs[sid]}])
        (stage/'candidate_mapping.tsv').write_text((previous/'candidate_mapping.tsv').read_text().rstrip()+'\n'+sid+'\tadditional_candidate\tV13 alternate80\n')
        (stage/'design_summary.md').write_text((previous/'design_summary.md').read_text()+
            '\n另加一条 80 aa 从头设计候选，来自 V13 的独立骨架生成分支。用相同目标 MSA 在 ESMFold2 中做独立多种子复评，并检查表位、界面置信度、局部几何和标准三聚体对齐后的结合姿态。序列另经公共参考库相似性检查和可开发性代理指标筛查。\n',encoding='utf8')
        src=(old/'validate_portal_csv.cjs').read_text().replace('result.count!==2','result.count!==3')
        z=subprocess.run(['node','-e',src.replace('process.argv[2]','process.argv[1]'),str(stage/'sequences.csv')],check=True,capture_output=True,text=True)
        m=json.loads((previous/'manifest.json').read_text())
        m.update(selected=[x['name'] for x in orig]+[sid],excluded_controls=['v20_p74N'],portal_parser_verified=json.loads(z.stdout),esmfold2_review=str(r/'REPORT.md'),method_summary_characters=len((stage/'design_summary.md').read_text()))
        (stage/'manifest.json').write_text(json.dumps(m,indent=2))
        (stage/'README.md').write_text('三条候选的 TL1A 提交草稿，保留原主备选并加入 alt80。公开前端校验通过。登录后模板、正式服务器验收和官方新颖性待核实。未上传。\n',encoding='utf8')
        files=['sequences.csv','candidate_mapping.tsv','design_summary.md','manifest.json','README.md']
        (stage/'checksums.sha256').write_text(''.join(hashlib.sha256((stage/n).read_bytes()).hexdigest()+'  '+n+'\n' for n in files))
        subprocess.run(['sha256sum','--check','--quiet','checksums.sha256'],cwd=stage,check=True)
        stage.rename(dest)
    decision['draft']=str(dest)
else:
    decision['draft']=str(p/'submissions/TL1A/20261121_v01')
(r/'decision.json').write_text(json.dumps(decision,indent=2))
lines=['# alt80 标准 MSA 多种子复核','',
'种子 42 为原 ESMFold2 预测，43–45 为本轮新增，模型、MSA、单样本、20 loops、200 步和精度均一致。',
'姿态比较考虑三聚体六种链置换，在对齐目标较稳定的 80% Cα 后比较 binder Cα。接触重叠按重原子 5 Å 内残基对计算，糖基化距离为代理指标。','',
'|种子|ipSAE 10/10|ipSAE 15/15|姿态 RMSD Å|接触 Jaccard|糖基位点距离 Å|通过内部门槛|',
'|---|---:|---:|---:|---:|---:|---|']
for x in rows:
    lines.append(f"|{x['seed']}|{x['ipSAE']['10']:.4f}|{x['ipSAE']['15']:.4f}|{x['binder_pose_CA_RMSD_A']:.2f}|{x['contact_Jaccard']:.2f}|{x['minimum_glycosite_ND2_A']:.2f}|{x['seed_gate_pass']}|")
lines += ['',f'仅按界面置信度和姿态一致性通过 {pose_count}/4。计入糖基风险等内部条件后通过 {count}/4。是否加入草稿：{passed}。',
'种子 42 的界面接触残基对 PAE 中位数：alt80 3.09 Å，v12_02 17.48 Å，v12_07 15.27 Å。原主备选在同一预测中仍有表面接触，但大部分接触的相对位置置信度低。',
f"alt80 疏水残基暴露面积比例 {dev['hydrophobic_SASA_fraction']:.1%}，不稳定指数代理 {dev['instability_index_proxy']:.1f}。属于可开发性风险提示，尚无实测表达、热稳定性或亲和力。",
f'本地公开参考库筛查无高相似警报：{novelty}。官方冻结参考库新颖性仍待核实。']
lines += ['', '8 Å 是本轮预先设定的项目内部糖基位点距离预警线。未显式建模糖链，不由距离推断实际碰撞。2RE9 的表达系统为大肠杆菌；公开赛题未核实本次湿实验靶蛋白是否为糖基化构建。来源：https://www.rcsb.org/structure/2RE9 、https://academic.oup.com/biomedgerontology/article/65A/11/1165/596564 、https://aiprotein.sjtu.edu.cn/targets 。']
for x in rows:
    d=min(x['glycosite_distances'],key=lambda y:y['distance_A'])
    lines.append(f"种子 {x['seed']} 最近糖基候选位点 N{d['UniProt']}（链 {d['chain']}），距 binder 第 {d['binder_residue']} 位重原子 {d['distance_A']:.2f} Å。")
cross=json.loads((r/'cross-model-pose-review.json').read_text())
lines += ['', '## 历史 AF2 和 OF3 姿态对照','','|模型|重复|姿态 RMSD Å|接触 Jaccard|','|---|---|---:|---:|']
for x in cross:
    lines.append(f"|{x['engine']}|{x['replicate']}|{x['pose_RMSD_to_ESMFold2_seed42_A']:.2f}|{x['contact_Jaccard_to_ESMFold2_seed42']:.2f}|")
(r/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
files=[r/n for n in ['REPORT.md','decision.json','pose-review.json','developability.json','sequence-screen/novelty-summary.json','decision-criteria.json','cross-model-pose-review.json']]
files += [r/f'seed{i}'/sid/n for i in [43,44,45] for n in ['model.cif','model.pdb','confidence-native.npz','result.json','model_10_10.txt','model_15_15.txt']]
(r/'checksums.sha256').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f.relative_to(r))+'\n' for f in files))
subprocess.run(['sha256sum','--check','--quiet','checksums.sha256'],cwd=r,check=True)
print('\n'.join(lines),flush=True)

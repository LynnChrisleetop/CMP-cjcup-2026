
from pathlib import Path
import json,datetime,subprocess,hashlib
r=Path(__file__).resolve().parent
assert (r/'validation-complete.json').exists()
summary=json.loads((r/'summary.json').read_text());new=summary[0]
assert new['id']=='v18_b2_d1' and new['AF2']['n']==2 and new['OF3']['n']==4
assert max(new[e]['ipSAE10']['max'] for e in ['AF2','OF3'])<.2,'Unexpected signal: manually review before finalization'
v17=r.parent/'stable-epitope-beta-v17-20261119'
parent=next(x for x in json.loads((v17/'summary.json').read_text()) if x['id']=='v17_bb03_c1')
manifest={line.split('  ',1)[1]:line.split('  ',1)[0] for line in (v17/'SHA256SUMS').read_text().splitlines()}
key=str((v17/'summary.json').relative_to(r.parent))
assert hashlib.sha256((v17/'summary.json').read_bytes()).hexdigest()==manifest[key]
(r/'parent-prediction-comparison.json').write_text(json.dumps({'parent':parent,'new':new,'parent_summary_matches_frozen_V17_hash':True,'note':'Same standard target MSA and same backend revision; parent results reused, not rerun in V18'},indent=2))
conclusions=[
'本轮以V17三个折叠通过骨架为基础，测试15个固定姿态和24个带刚体最小化的正式设计条件；没有设计通过包埋与侧链互补的联合门槛。',
'保留失败项与筛选理由。多数推近方案增加包埋的同时引入排斥；局部刚体优化常通过减小包埋来降低能量，因此不能宣称达到原定包埋目标。',
'唯一侧链改善探索项v18_b2_d1相对父本改动6个暴露界面残基；Rosetta dG由-7.52到-15.29 REU，形状互补0.476到0.548，未满足极性指标9到6，但总界面dSASA由1094.9降至1029.3 Å²（约-6%）。REU不是实验自由能。',
'该探索项通过双模型单体折叠筛选：最低pLDDT91.57、最大RMSD1.42 Å；其靶点骨架、非界面序列保持不变，无<1.5 Å严重链间重原子碰撞。',
f"标准目标MSA盲验证已完成：AF2两模型平均ipSAE10={new['AF2']['ipSAE10']['mean']:.5f}，OF3四种子平均={new['OF3']['ipSAE10']['mean']:.5f}；未获得可信结合支持，不升级候选。",
'父本v17_bb03_c1的OF3平均ipSAE10为0.03379，当前变体没有改善其微弱信号。局部Rosetta指标改善不能替代独立复合物预测。',
'原主选d20_v12_02、备选d20_v12_07和alt80_design_3_0保留。复用18个同版本冻结对照结构；本轮新计算8个单体结构和6个复合物结构。',
'下一步若继续该β分支，需要扩大界面拓扑调整，例如在保留β核心的同时重塑表面环/边缘链，并在多个目标构象下优化；不建议仅继续压近同一骨架或只筛更低Rosetta能量。上述后续方案尚未启动。',
'PyRosetta残基命名和新版DockingPartners接口错误已修复；预处理造成的能量偏差已修正。最终预测没有未解决报错。未新开A100；AF2使用L4，OF3使用现有远程服务。',
'全部结果为计算证据；未完成实验结合验证，也不能宣称赛事官方新颖性通过。']
(r/'decisions.json').write_text(json.dumps({'time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'new_promoted_binders':[],'main':'d20_v12_02','backup':'d20_v12_07','retained_control':'alt80_design_3_0','conclusions':conclusions},ensure_ascii=False,indent=2))
(r/'pipeline-status.json').write_text(json.dumps({'stage':'complete','time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'new_promoted_binders':0}))
py='/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python'
for name in ['write_report.py','final_verify.py']:subprocess.run([py,str(r/name)],check=True)
res=subprocess.run(['sha256sum','--check','--quiet',str(r/'SHA256SUMS')],cwd=r.parent,capture_output=True,text=True)
print('CHECKSUM_EXIT',res.returncode,res.stdout[-1000:],res.stderr[-1000:])
assert res.returncode==0

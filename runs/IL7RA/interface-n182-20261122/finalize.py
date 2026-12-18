
import json,hashlib,subprocess
from pathlib import Path
from statistics import mean
r=Path(__file__).resolve().parent
old=r.parent/'pilot-20261121'
read=lambda p:json.loads(p.read_text())
rows=read(r/'interface-review/summary.json');assert len(rows)==17
ref=[x for x in read(old/'interface-review/summary.json') if x['id']=='design_1_1']
refesm=read(r.parent/'design-1-1-recheck-20261121/recheck.json')
original=next(z for z in refesm if z['seed']==42)
mh=hashlib.sha256((r/'af2-complex/target.a3m').read_bytes()).hexdigest()
assert (r/'of3-complex/target.a3m').read_bytes()==(r/'af2-complex/target.a3m').read_bytes()==(r/'esmfold2-complex/inputs/target.a3m').read_bytes()
assert [x['id'] for x in read(r/'validation-selection.json')]==['interface_03','interface_07']
for sid in ['interface_03','interface_07']:
 a=read(r/'af2-complex'/sid/'input-audit.json')
 assert a['lengths']==[219,80] and a['msa_sha256']==mh and a['MSA_input_rows']==535 and a['template_atom_mask_sum']==0
 o=read(r/'of3-complex'/(sid+'.server-status.json'))
 ch=list(o['query_summary']['queries'].values())[0]['chains']
 assert [len(x['sequence']) for x in ch]==[219,80] and mh in ch[0]['main_msa_file_paths'][0] and o['options']['use_templates'] is False
 for base in [r/'esmfold2-complex/predictions']+([r/'esmfold2-complex'/f'seed{i}' for i in [43,44,45]] if sid=='interface_03' else []):
  e=read(base/sid/'result.json');assert e['msa_sha256']==mh and e['target_msa_rows']==535 and e['templates'] is False and e['binder_msa']=='query only'
reference_contact=set(original['contacts_uniprot'])
gref=read(r.parent/'design-1-1-recheck-20261121/N182-proxy.json')
lines=['# IL-7Rα design_1_1 替代界面与 N182 复核','',
'以 ESMFold2 种子 42 的可重复替代姿态作为局部设计起点。固定靶序列、骨架及 binder 68 个位置，使用 SolubleMPNN 提案，7 条经同条件侧链重排比较。保留原序列，复跑单体且复用其同配置既有复合物作对照。',
'以 N182 位点附近的已解析二糖模板做几何代理筛选。对 interface_03 的结构另测四个小位移，0.8 Å 切向位移使最近距离增加 0.64 Å，但未满足极性和界面能量相对未位移构型变差。大位移能量损失更明显。位移仅作几何诊断，盲验证只输入序列和 MSA。','',
'完整 219 aa 目标、80 aa binder、535 条标准目标 MSA，SHA256 '+mh+'。AF2 两模型、OF3 四种子、两个新序列皆做 ESMFold2 seed42；interface_03 再补 43–45，与原序列的四个种子配对。','',
'|序列|AF2 平均 ipSAE10|OF3 平均 ipSAE10|ESMFold2 平均 ipSAE10|','|---|---:|---:|---:|']
for sid in ['parent_1_1','interface_03','interface_07']:
 vals=[]
 for en in ['AF2','OF3','ESMFold2']:
  qq=(refesm if en=='ESMFold2' else [x for x in ref if x['engine']==en]) if sid=='parent_1_1' else [x for x in rows if x['id']==sid and x['engine']==en]
  vals.append(f"{mean(x['ipSAE']['10'] for x in qq):.4f} (n={len(qq)})")
 lines.append('|'+sid+'|'+'|'.join(vals)+'|')
lines+=['','|序列|ESMFold2 种子|ipSAE10|相对设计起点姿态 RMSD Å|相对原序列 seed42 靶面 Jaccard|N182 探针靶点相容/同时不撞 binder|','|---|---:|---:|---:|---:|---:|']
for x in [z for z in rows if z['engine']=='ESMFold2']:
 a=set(x['contacts_uniprot']);j=len(a&reference_contact)/max(1,len(a|reference_contact))
 zz=[z for z in x['N182_probe'] if z['target_overlap']==0]
 lines.append(f"|{x['id']}|{x['replicate'][4:]}|{x['ipSAE']['10']:.4f}|{x['pose_RMSD_A']:.2f}|{j:.2f}|{len(zz)}/{sum(z['binder_overlap']==0 for z in zz)}|")
lines+=['','原序列同定义的二糖探针在种子 42–45 的靶点相容数量为 3、2、8、0，前三个种子的相容探针均未与 binder 重叠。零个靶点相容意味着模板采样不足以判别该结构的 binder 兼容性。代理结果不代表比赛试剂实际糖型或占据率。']
nov=read(r/'patents/novelty-report.json')
lines+=['',f"IL-7Rα 相关 6 件公开专利中提取 {nov['reference_count']} 条去重后蛋白记录或片段，包含 US11098128B2 的 51 条长度核验 ST25 蛋白记录。原序列及两条复评变体未触发查询覆盖 ≥80% 且序列一致性 >70% 的提醒。部分 VHH 和肽专利的专用完整序列表未取得，公开筛查范围不足以推断官网新颖性。"]

lines+=['','## 结论','',
'两条变体的 AF2/OF3 界面证据未能支持替代结合姿态。局部结构几何和 ESMFold2 的重复性只用于更新研究短名单。原序列仍为对照，本轮不建立 IL-7Rα 提交草稿。','',
'专利文献来源及可提取范围：']
for x in read(r/'patents/index.json'):
 lines.append(f"- [{x['id']}]({x['url']})，{nov['sources'][x['id']]['extracted_records']} 条抽取记录（含去重前重复或片段）。")

(r/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
print('\n'.join(lines))

files=[r/n for n in ['REPORT.md','local-summary.json','shift-summary.json','fold-summary.json','validation-selection.json','interface-review/summary.json','patents/coverage.json','patents/novelty-report.json','patents/references.fasta','patents/reference-map.json','af2-complex/target.a3m']]
files.extend(p for p in r.glob('interface-review/*/*/*') if p.name in ['model.pdb','model_10_10.txt','model_15_15.txt'])
files.extend(p for p in r.glob('esmfold2-complex/*/*/*') if p.name in ['model.cif','confidence-native.npz','result.json'])
(r/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(r).as_posix()+'\n' for p in files))
subprocess.run(['sha256sum','--check','--quiet','SHA256SUMS'],cwd=r,check=True)
print('verified files',len(files))

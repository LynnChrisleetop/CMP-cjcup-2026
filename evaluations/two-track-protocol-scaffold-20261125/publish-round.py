import csv
import datetime
import hashlib
import json
import re
import subprocess
from pathlib import Path

root=Path(__file__).resolve().parent
project=root.parents[1]
branches=('TL1A/rfd3','TL1A/bindcraft','IL7RA/c25','IL7RA/alternate','IL7RA/alternate-boltz')
phases=('crossover/paper_schedule','IL7RA/c25','crossover/history','TL1A/rfd3','IL7RA/alternate','TL1A/bindcraft','IL7RA/alternate-boltz')

def load(path,default=None):
    p=root/path
    return json.loads(p.read_text()) if p.is_file() else default

def table(path,delimiter):
    with path.open(newline='') as f:
        return list(csv.DictReader(f,delimiter=delimiter))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

events={}
for line in (root/'queue.tsv').read_text().splitlines():
    at,phase,status=line.split('\t')
    entry=events.setdefault(phase,[])
    entry.append(dict(time=at,state=status))
assert all(x in events and events[x][-1]['state']=='0' for x in phases)
assert (root/'FIRST_QUEUE_EXITED').is_file() and (root/'SECOND_QUEUE_EXITED').is_file() and (root/'THIRD_QUEUE_EXITED').is_file()

crossover=load('crossover/decision.json')
assert crossover['stage']=='complete' and crossover['n_predictions']==12
evidence=load('evidence/score-contract-report.json')
assert evidence['synthetic_cases']==18 and evidence['historical_cases']==9
subprocess.run(['sha256sum','--check','--quiet','SHA256SUMS'],cwd=root/'evidence',check=True)

applied=load('ledger-apply.json')
dry=load('ledger-dry-run.json')
assert dry['new_candidates']==dry['new_evaluations']==0 and dry['updated_candidates']==[]
registry={r['candidate_id']:r for r in table(project/'registry/candidates.tsv','\t')}
written=[q for q in table(project/'registry/evaluations.tsv','\t') if q['evaluation_id'].startswith(root.name+':')]
assert len(written)==len({z['evaluation_id'] for z in written})==applied['new_evaluations']
for row in written:
    result=project/row['summary_path']
    assert all((result.parent/f).is_file() for f in ('result.json','model.pdb','confidence-native.npz'))
    assert row['candidate_id'] in registry

drafts=load('draft-changes.json')
for track,record in drafts.items():
    old=project/'submissions'/track/'20261125_v08'
    new=project/record['draft']
    for path in old,new:
        subprocess.run(['sha256sum','--check','--quiet','SHA256SUMS'],cwd=path,check=True)
    seq=table(new/'sequences.csv',',')
    assert len(seq)==record['count']<=20
    assert len({e['name'] for e in seq})==len({e['sequence'] for e in seq})==len(seq)
    assert all(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}',e['sequence']) for e in seq)
    assert not record['submitted'] and not record['uploaded']

summary={}
for path in branches:
    w=root/path
    asserted=load(path+'/evaluation-state.json')
    decision=load(path+'/decisions.json')
    rows=load(path+'/ledger-proposals.json',[])
    folds=load(path+'/monomer/results.json',{})
    props=load(path+'/properties/summary.json',[])
    if asserted and asserted.get('stage')!='complete':
        raise ValueError((path,asserted))
    assert asserted is not None and decision is not None,(path,'required decision missing')
    assert not decision.get('qualified',[]) or props,(path,'qualified properties missing')
    nomination=load(path+'/nominations.json',[])
    models=load(path+'/model-records.json',[])
    screen=[v for v in decision.get('observations',[]) if v['seed']==69]
    previous_pool=set()
    for v in rows:
        if v.get('geometry_pass') is True:
            previous_pool.add(v.get('backbone',v['id']))
    begin=next(t for t in reversed(events[path]) if t['state']=='started')
    elapsed=(datetime.datetime.fromisoformat(events[path][-1]['time'])-datetime.datetime.fromisoformat(begin['time'])).total_seconds()
    summary[path]=dict(registered_proposals=len(rows),geometry_passed=sum(x.get('geometry_pass') is True for x in rows),
        geometry_qualified_family_count=len(previous_pool),monomer_evaluated=len(folds),
        monomer_passed=sum(x['passed'] for x in folds.values()),nominated=len(nomination),
        full_screen=len(screen),model_records=len(models),heldout_qualifiers=decision.get('qualified',[]),
        property_qualifiers=[x['id'] for x in props if x['eligible_to_screen_novelty']],
        decision=decision,stage_counts=load(path+'/stage-counts.json'),wall_seconds=elapsed,
        wall_time_includes_cpu=True)

preflight_paths=['evidence/score-contract-report.json','evidence/draft-coverage-report.json',
                 'TL1A/a53n-paper-collision-audit.json','TL1A/rfd4-native-archive-audit.json',
                 'TL1A/collision-repack/mechanism-summary.json','TL1A/matched-input-audit.json',
                 'IL7RA/alternate/surface-audit.json','TL1A/scaffold-arm-comparison.json',
                 'TL1A/bindcraft-partial/partial-rejection-detail.json',
                 'TL1A/rfd3/dual-motif-full-reproduction.json','IL7RA/alternate-boltz/mechanism-summary.json','evidence/optional-tool-readiness.json']
output=dict(status='complete',preregister=load('preregister.json'),gpu='NVIDIA A100-SXM4-80GB on authorized OpenFold3 host',
            used_trisol=False,used_volcano=False,queue=events,crossover=crossover,branches=summary,
            local_controls=preflight_paths,ledger=applied,selector=load('selector/coverage.json'),runtime_evidence='runtime/environment.txt',weight_checksums='runtime/checkpoint-files.sha256',
            draft_outputs=drafts,official_profile_verified=False,official_novelty_verified=False,
            scaffold_budget_evidence=load('TL1A/scaffold-arm-comparison.json'),
            uploaded=False,submitted=False)
(root/'round-summary.json').write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')

tldr=[
    '# 长江杯双赛道跨日程与独立骨架复核',
    '',
    '已授权 OpenFold3 环境的单张 A100 串行完成计算队列。两个赛道保留带校验和的本地草稿。',
    '',
    '## TL1A 跨日程',
    '',
]
a=crossover['a53n']
tldr.append(f"完整配对矩阵 {crossover['n_predictions']} 项。A53N 同一 Arg31–Tyr117 碰撞复现状态为 {a['hard_collision_reappeared']}，条件与最终草稿角色见登记。")
tldr+=['','|候选|种子|论文日程分差|历史日程分差|符号翻转|','|---|---:|---:|---:|---|']
for row in crossover['profile_pairs']:
    p=row['profile_delta']['paper_schedule']['best_pair_min']
    h=row['profile_delta']['history']['best_pair_min']
    tldr.append(f"|{row['candidate']}|{row['seed']}|{p:+.4f}|{h:+.4f}|{'是' if row['rank_reversal'] else '否'}|")
tldr+=['','## 设计分支','','|分支|登记序列|几何通过|单链通过|首筛|留出通过|','|---|---:|---:|---:|---:|---:|']
for name,row in summary.items():
    tldr.append(f"|{name}|{row['registered_proposals']}|{row['geometry_passed']}|{row['monomer_passed']}|{row['full_screen']}|{len(row['heldout_qualifiers'])}|")
tldr+=['',
       'RFD3 的两个接触片段提高了在完整三聚体中复现设计姿态的程度。进入完整复评的代表为 0.1746，较同批亲本 0.5182 偏低。邻亚基界面置信度仍弱。该代表已停止留出。',
       'BindCraft 在同样的 1800 秒上限完成首段优化并落盘。完整原生轨迹止于计算预算。单独留档的中间结构整合至严格统一靶点后出现 6 处硬碰撞，未进入单链或复合物预测。',
       'IL‑7Rα c25 改型首筛分差 +0.0472，首个留出降到 +0.0013，姿态两次保持。PXDesign 的四个骨架和 BoltzGen 的两个配对骨架都停在几何。BoltzGen 的 N182 排斥条件增加了该位点距离，候选同时贴近 N151，近距接触支持也下降。',
       '',
       '## 本地登记与草稿','',
       f"中央登记增加 {applied['new_candidates']} 条候选和 {applied['new_evaluations']} 条复评记录。新版草稿 TL1A {drafts['TL1A']['count']} 条，IL‑7Rα {drafts['IL7RA']['count']} 条。官方评分和新颖性待确认。两赛道均未上传或提交。"]
(root/'round-summary.md').write_text('\n'.join(tldr)+'\n')
manifest=['round-summary.json','round-summary.md','preregister.json','queue.tsv','crossover/matrix.tsv','crossover/decision.json',
          'draft-changes.json','crossover/matched-profile-geometry.json','runtime/environment.txt','runtime/checkpoint-files.sha256','candidate-provenance.tsv','model-observations.tsv','ledger-apply.json','ledger-dry-run.json',
          'evidence/SHA256SUMS','selector/coverage.json','selector/pre-complex-features.tsv','selector/model-proxy-labels.tsv']
manifest.extend(p for p in preflight_paths if (root/p).is_file())
for branch in branches:
    manifest.extend(f'{branch}/{name}' for name in ('decisions.json','evaluation-state.json','model-records.json','ledger-proposals.json',
                    'stage-counts.json','properties/summary.json') if (root/branch/name).is_file())
(root/'SUMMARY-SHA256SUMS').write_text(''.join(f'{sha(root/m)}  {m}\n' for m in dict.fromkeys(manifest)))
subprocess.run(['sha256sum','--check','--quiet','SUMMARY-SHA256SUMS'],cwd=root,check=True)
print(json.dumps(dict(status='complete',draft_counts={k:x['count'] for k,x in drafts.items()},verified_model_records=len(written))))

from pathlib import Path
import csv,json,hashlib,subprocess
from datetime import datetime
r=Path(__file__).resolve().parent
load=lambda p:json.loads((r/p).read_text())
routes={}
for f in sorted(r.glob('**/decisions.json')):
 if f.parts[len(r.parts)] not in ('TL1A','IL7RA'):continue
 q=f.parent.relative_to(r)
 rows=load(q/'decisions.json')
 s=q/'stage-counts.json'
 routes[str(q)]=dict(decisions=rows,counts=load(s) if (r/s).is_file() else None)
events=[dict(zip(('at','route','status'),l.split('\t'))) for l in (r/'queue.tsv').read_text().splitlines()]
last={x['route']:x['status'] for x in events}
if any(x!='0' for x in last.values()):raise ValueError(last)
drafts=load('draft-changes.json')
ledger=load('ledger-apply.json')
dry=load('ledger-dry-run.json')
assert all(dry[k]==0 for k in ('new_candidates','new_evaluations'))
e=dict(routes=routes,queue=events,drafts=drafts,ledger=ledger,submitted=False,uploaded=False)
(r/'round-summary.json').write_text(json.dumps(e,ensure_ascii=False,indent=2)+'\n')
lines=['# 长江杯双赛道表面改良与接近方向复核','', '## 路线结果','']
for name,status in last.items():
 begin=next(x['at'] for x in events if x['route']==name and x['status']=='started')
 end=next(x['at'] for x in reversed(events) if x['route']==name)
 wall=(datetime.fromisoformat(end)-datetime.fromisoformat(begin)).total_seconds()
 lines.append(f'- {name}，队列阶段墙钟 {wall:.0f} 秒（含输入准备与分析）。')
for name,entry in routes.items():
 d=entry['decisions']
 lines.append(f'- {name}，完整复评观测 {len(d.get("observations",[]))} 项，留出通过 {len(d.get("qualified",[]))} 条。')
 if entry['counts']:lines.append('  '+json.dumps(entry['counts'],ensure_ascii=False))
 for o in d.get('observations',[]):
  lines.append(f'  - {o["candidate"]} seed {o["seed"]}，最佳链对配对分差 {o["delta"]["best_pair_min"]:+.4f}，姿态 RMSD {o["pose_to_source"]["binder_rmsd_A"]:.2f} Å。')
lines+=['','## 共同证据','',
'- 新颖性复核覆盖 TL1A 6 条和 IL‑7Rα 4 条基线草稿。逐序列依据和覆盖缺口见 evidence/novelty-coverage.tsv。',
'- IL‑7Rα 双糖链及受体构象审计见 IL7RA/whole-binder-audit.json 和各路线的 surface-audit.json。',
'- TL1A 原子表面疏水斑块复查见 TL1A/position-audit.json。固定骨架改型的性质检查随路线保存。','',
'## 草稿与登记','']
for t,x in drafts.items():
 lines.append(f'- {t} {x["count"]} 条，新增 {len(x["added"])} 条。{x["draft"]}')
lines+=[f'- 中央登记新增 {ledger["new_candidates"]} 条候选记录、{ledger["new_evaluations"]} 条复评记录。','- 官方评分和新颖性待确认，两赛道均未上传或提交。']
(r/'round-summary.md').write_text('\n'.join(lines)+'\n')
names=['round-summary.json','round-summary.md','preregister.json','queue.tsv','draft-changes.json','candidate-provenance.tsv','model-observations.tsv','ledger-apply.json','ledger-dry-run.json','evidence/novelty-SHA256SUMS']
names += [p for p in ('TL1A/position-audit.json','TL1A/selection-audit.json','IL7RA/whole-binder-audit.json') if (r/p).is_file()]
for k in routes:
 names += [str(p.relative_to(r)) for p in (r/k).glob('*.json') if p.name not in ('panel.json','ledger-proposals.json')]
(r/'SUMMARY-SHA256SUMS').write_text(''.join(f'{hashlib.sha256((r/p).read_bytes()).hexdigest()}  {p}\n' for p in dict.fromkeys(names)))
subprocess.run(['sha256sum','-c','--quiet','SUMMARY-SHA256SUMS'],cwd=r,check=True)

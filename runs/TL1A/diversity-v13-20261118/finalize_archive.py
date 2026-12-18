from pathlib import Path
import json,shutil,datetime,hashlib
r=Path(__file__).resolve().parent;p=r.parents[2]
assert (r/'completion-review.json').exists()
assert json.loads((r/'final-data-validation.json').read_text())['status']=='complete'
marker='<!-- v13-diversity-20261118 -->'
report='TL1A_V13骨架与表位多样性探索_2026-11-18.md'
note='V13多样性探索已完成：12个新骨架、24条初始序列，另生成56条SolubleMPNN提案；本轮共94个新预测。主候选d20_v12_02、备选d20_v12_07和原对照保持不变。alt80_design_3_0仅保留为研究分支，尚无跨模型稳定的独立折叠或正交表位候选；公共库筛查不等于官方新颖性或实验结合通过。'
backup=r/'document-backups';backup.mkdir(exist_ok=True)
for rel in ['README.md','docs/handbook/长江杯2026_AI蛋白质设计挑战赛_参赛执行手册.md','docs/decisions.md','docs/methods-draft.md']:
 f=p/rel;s=f.read_text()
 if marker in s:continue
 dest=backup/rel;dest.parent.mkdir(parents=True,exist_ok=True)
 if not dest.exists():shutil.copy2(f,dest)
 link=('docs/' if rel=='README.md' else '../' if '/handbook/' in rel else '')+report
 block=marker+'\n## V13 多样性探索完成（2026-11-18）\n\n'+note+'详见[完整报告]('+link+')。\n\n'
 if rel.endswith('decisions.md'):
  s+='\n\n'+block+'决策：不以单一强预测替换已保留主备；后续优先改变实际折叠拓扑、重新选择远离既有表位及潜在糖基化邻域的位点，并在扩量前检查生成结果确实满足条件。\n'
 else:
  a,sep,b=s.partition('\n');s=a+'\n\n'+block+b.lstrip('\n')
 if '/handbook/' in rel:s=s.replace('版本：v1.3','版本：v1.4')
 if rel=='docs/methods-draft.md':s=s.replace('当前v11_07主候选、v11_06备选','历史V11阶段为v11_07主候选、v11_06备选；当前为v12_02主候选、v12_07备选')
 f.write_text(s)
status={'stage':'complete','time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'predictions':94,'priority':'d20_v12_02','backup':'d20_v12_07','new_promotions':[],'report':str(p/'docs'/report),'all_submitted_jobs_completed':True}
(r/'status.json').write_text(json.dumps(status,indent=2))
(r/'progress.md').write_text('# V13 completed\n\nAll submitted jobs completed; 94 new predictions validated. Main and backup unchanged. See completion-review.md and final-data-validation.json. No pending run or continuous background monitoring claim.\n')
roots=[r,p/'runs/TL1A/af2-diversity-v13-20261118',p/'selections/TL1A/v13-20261118']+sorted((p/'runs/TL1A').glob('of3-diversity-v13-*-20261118'))
exclude={'SHA256SUMS','checksum-verification.json','live-status.json','latest-server-status.json'}
files={p/'docs'/report}
for root in roots:
 for f in root.rglob('*'):
  if not f.is_file() or f.is_symlink():continue
  if f.name in exclude or any(part in {'__pycache__','weights','checkpoints','cache'} or part.endswith('-tmp') for part in f.relative_to(root).parts):continue
  files.add(f)
def digest(f):
 h=hashlib.sha256()
 with f.open('rb') as s:
  for chunk in iter(lambda:s.read(8*1024*1024),b''):h.update(chunk)
 return h.hexdigest()
entries=[(digest(f),f) for f in sorted(files)]
(r/'SHA256SUMS').write_text(''.join(h+'  '+str(f.relative_to(p))+'\n' for h,f in entries))
bad=[str(f) for h,f in entries if digest(f)!=h]
check={'status':'pass' if not bad else 'failed','files':len(entries),'mismatches':bad,'manifest_sha256':digest(r/'SHA256SUMS'),'time':datetime.datetime.now(datetime.timezone.utc).isoformat()}
(r/'checksum-verification.json').write_text(json.dumps(check,indent=2));print(json.dumps(check));assert not bad

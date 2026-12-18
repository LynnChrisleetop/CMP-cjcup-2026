from pathlib import Path
import json,time,subprocess,sys,hashlib
r=Path(__file__).resolve().parent
q=r/'TL1A'
def check(f):
 try:return json.loads(f.read_text())['stage']
 except (FileNotFoundError,json.JSONDecodeError):return None
for _ in range(220):
 states=[check(q/f'status-{s}.json') for s in (46,47)]
 if 'failed' in states:raise RuntimeError(states)
 if states==['complete','complete'] and (r/'IL7RA/confirmation-complete.json').exists():break
 subprocess.run([sys.executable,str(r/'collect.py')],check=True,stdout=subprocess.DEVNULL)
 time.sleep(20)
else:raise TimeoutError('Panel incomplete')
subprocess.run([sys.executable,str(q/'audit.py')],check=True)
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
read=lambda p:json.loads(p.read_text())
s=read(r/'scores.json')
a=read(q/'audit.json')
g=read(r/'IL7RA/geometry.json')
report='# 双突变与短骨架复评\n\nTL1A 双突变在相同种子下与 alt80 亲本比较，保留原草稿。\n\n'+json.dumps(a,ensure_ascii=False,indent=2)+'\n\nIL-7Rα 独立骨架生成记录 '+str(len(g))+' 条，初筛通过 '+str(sum(x['prelim_pass'] for x in g))+' 条。\n\n'+json.dumps(s,ensure_ascii=False,indent=2)+'\n\n两个赛道均未上传或提交。\n'
(r/'REPORT.md').write_text(report,encoding='utf-8')
files=[r/'REPORT.md',r/'scores.json',r/'protocol.json',q/'audit.json',r/'IL7RA/geometry.json',r/'IL7RA/selected.json']
files+=sorted(r.glob('**/result.json'))
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(r)}\n' for f in files))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)

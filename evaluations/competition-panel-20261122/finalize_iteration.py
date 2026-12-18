import hashlib,json,time,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
x=r/'IL7RA/local-iteration/default-recheck'
for _ in range(240):
    paths=[x/f'status-{seed}.json' for seed in (46,47)]
    states=[]
    for p in paths:
        if p.exists():
            try:states.append(json.loads(p.read_text())['stage'])
            except json.JSONDecodeError:pass
    if 'failed' in states:raise RuntimeError(states)
    if (r/'complete.json').exists() and states==['complete']*2:break
    time.sleep(15)
else:raise TimeoutError('Iteration wait')
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
files=[r/k for k in ('REPORT.md','panel-summary.json','pose-summary.json','priority.json','protocol.json','IL7RA/local-iteration/comparison.json','IL7RA/local-iteration/selection.json')]
files.extend(r.glob('*/seed*/*/result.json'))
files.extend(x.glob('seed*/*/result.json'))
m=r/'SHA256SUMS'
m.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet',m.name],cwd=r,check=True)
(r/'iteration-complete.json').write_text(json.dumps({'result_count':10,'checksummed':len(files),'submitted':False}))

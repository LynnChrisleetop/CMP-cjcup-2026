import json,time,sys,subprocess,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
while True:
    states=[]
    for track in ('IL7RA','TL1A'):
        for seed in (46,47):
            f=r/track/f'status-{seed}.json'
            if f.exists():
                try:states.append(json.loads(f.read_text())['stage'])
                except json.JSONDecodeError:pass
    if 'failed' in states:raise RuntimeError('Prediction worker reported failure; see status JSON')
    if states==['complete']*4:break
    time.sleep(15)
subprocess.run([sys.executable,str(r/'pose_panel.py')],check=True)
subprocess.run([sys.executable,str(r/'collect.py')],check=True)
assert sum(len(x['scores']) for x in json.loads((r/'panel-summary.json').read_text()))==8
files=[r/k for k in ('REPORT.md','panel-summary.json','pose-summary.json','priority.json','protocol.json')]
files.extend(r.glob('*/seed*/*/result.json'))
(r/'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(r)}\n' for p in sorted(files)))
subprocess.run(['sha256sum','--check','--quiet','SHA256SUMS'],cwd=r,check=True)
(r/'complete.json').write_text(json.dumps({'result_count':8,'checksummed':len(files),'submitted':False}))

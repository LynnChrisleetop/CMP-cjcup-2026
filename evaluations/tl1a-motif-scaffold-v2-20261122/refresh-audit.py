from pathlib import Path
import subprocess,sys,time,json
r=Path(__file__).resolve().parent
previous=-1
for _ in range(150):
    arms=[r/'wide_anchor',r/'core_anchor']
    items=[p for d in arms for p in (d/'ESM/seed46').glob('*/result.json')]
    if len(items)!=previous:
        done=subprocess.run([sys.argv[1],str(r/'audit-low-score.py')],stdout=subprocess.DEVNULL)
        if done.returncode==0:previous=len(items)
    states=[json.loads((d/'screen-status.json').read_text())['stage'] for d in arms]
    if all(x in ('complete','failed') for x in states):
        break
    time.sleep(60)

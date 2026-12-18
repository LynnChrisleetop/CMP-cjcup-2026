import time,json,subprocess,sys
from pathlib import Path
q=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-holdout-20261123/seed48_a100')
w=Path(__file__).resolve().parent
for _ in range(150):
 f=q/'inference-status.json'
 if f.exists():
  state=json.loads(f.read_text()).get('stage')
  if state in ('complete','failed'):break
 time.sleep(30)
else: raise TimeoutError('seed48 still active')
subprocess.run([sys.executable,str(w/'pipeline.py'),'contact_retained'],cwd=w,check=True)

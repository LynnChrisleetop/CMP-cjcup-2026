from pathlib import Path
import json,time,subprocess
b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A')
af=b/'af2-beta-rescue-v15-20261119';r=b/'beta-validation-v15-20261119'
deadline=time.time()+3600
while time.time()<deadline:
 p=b/'af2-beta-v15-20261119/d20_v12_07/status.json'
 if p.exists() and json.loads(p.read_text()).get('stage')=='complete':break
 time.sleep(15)
else:raise TimeoutError('Original AF2 GPU1 worker did not finish')
with (r/'af2-rescue-worker.log').open('a') as f:
 subprocess.run(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python','-u',str(af/'worker.py'),'1',*json.loads((af/'sequences.json').read_text())],stdout=f,stderr=subprocess.STDOUT,check=True)

from pathlib import Path
import json,time,subprocess,sys
r=Path(__file__).resolve().parent;af=r.parent/'af2-diversity-v13-20261118'
while not (r/'af2-gpu1-complete.json').exists():
 for f in af.glob('fh96*/status.json'):
  if json.loads(f.read_text())['stage']=='failed':raise RuntimeError('AF2 precursor failure; inspect queue')
 time.sleep(10)
ids=json.loads((r/'mpnn-af2-selection.json').read_text())['ids']
subprocess.run([sys.executable,str(af/'worker.py'),'1',*ids],check=True)
(r/'af2-mpnn-selected-complete.json').write_text(json.dumps({'stage':'complete','ids':ids}))

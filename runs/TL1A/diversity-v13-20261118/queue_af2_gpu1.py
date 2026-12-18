from pathlib import Path
import json,time,subprocess,sys
r=Path(__file__).resolve().parent;af=r.parent/'af2-diversity-v13-20261118'
ids=[x['id'] for x in json.loads((r/'validation-selection/alternate80.json').read_text())['selected']]
while True:
 states=[json.loads((af/sid/'status.json').read_text()).get('stage') if (af/sid/'status.json').exists() else 'pending' for sid in ids]
 if 'failed' in states:raise RuntimeError('Alternate AF2 failure; stop queue for inspection')
 if all(x=='complete' for x in states):break
 time.sleep(10)
ids=[x['id'] for x in json.loads((r/'validation-selection/fourhelix96.json').read_text())['selected']]
subprocess.run([sys.executable,str(af/'worker.py'),'1',*ids],check=True)
(r/'af2-gpu1-complete.json').write_text(json.dumps({'stage':'complete','arm':'fourhelix96'}))

from pathlib import Path
import json,time,subprocess,sys
r=Path(__file__).resolve().parent
af=r.parent/'af2-diversity-v13-20261118'
while json.loads((r/'fourhelix96_loops/status.json').read_text())['stage'] not in ['complete','failed']:time.sleep(10)
subprocess.run([sys.executable,str(r/'setup_validation.py'),'fourhelix96_loops'],check=True)
for arm in ['fourhelix96_loops']:
 data=json.loads((r/'validation-selection'/(arm+'.json')).read_text())
 ids=[x['id'] for x in data['selected']]
 subprocess.run([sys.executable,str(af/'worker.py'),'0',*ids],check=True)
(r/'af2-gpu0-complete.json').write_text(json.dumps({'stage':'complete','arms':['fourhelix96_loops']}))

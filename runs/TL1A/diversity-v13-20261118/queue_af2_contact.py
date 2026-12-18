from pathlib import Path
import json,time,subprocess,sys
r=Path(__file__).resolve().parent
while not (r/'af2-consensus-complete.json').exists():time.sleep(10)
af=r.parent/'af2-diversity-v13-20261118'
subprocess.run([sys.executable,str(af/'worker.py'),'0','alt80_contact_01'],check=True)
(r/'af2-contact-complete.json').write_text(json.dumps({'stage':'complete','id':'alt80_contact_01'}))

from pathlib import Path
import json,time,subprocess,sys,os
r=Path(__file__).resolve().parent
dep=r/'d20_v11_02/status.json'
while True:
 try:state=json.loads(dep.read_text())['stage']
 except (FileNotFoundError,json.JSONDecodeError):state='waiting'
 if state=='complete':break
 if state=='failed':raise RuntimeError('dependency failed')
 time.sleep(10)
sys.exit(subprocess.call(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'worker.py'),'1','d20_v11_04','d20_v11_05'],cwd=r))

from pathlib import Path
import subprocess,json,traceback,sys,datetime
r=Path(__file__).resolve().parent
try:
 (r/'status.json').write_text(json.dumps({'stage':'preparing_sequences','time':datetime.datetime.now(datetime.timezone.utc).isoformat()}))
 subprocess.run([sys.executable,str(r/'prepare_sequences.py')],check=True,cwd=r)
 subprocess.run([sys.executable,str(r/'screen.py')],check=True,cwd=r)
except BaseException as e:
 (r/'status.json').write_text(json.dumps({'stage':'failed','error':str(e),'traceback':traceback.format_exc()}));raise

from pathlib import Path
import subprocess,sys,json,datetime,traceback
r=Path(__file__).resolve().parent
try:
 for name in ['score_ipsae.py','evaluate_predictions.py','review_interface_burial.py','review_fold_recovery.py','review_glyco_proximity.py','review_local_pose.py','review_auxiliary.py']:
  (r/'refresh-status.json').write_text(json.dumps({'stage':name,'time':datetime.datetime.now(datetime.timezone.utc).isoformat()}))
  subprocess.run([sys.executable,str(r/name)],check=True)
 (r/'refresh-status.json').write_text(json.dumps({'stage':'complete','time':datetime.datetime.now(datetime.timezone.utc).isoformat()}))
except BaseException as e:
 (r/'refresh-status.json').write_text(json.dumps({'stage':'failed','error':str(e),'traceback':traceback.format_exc()}));raise

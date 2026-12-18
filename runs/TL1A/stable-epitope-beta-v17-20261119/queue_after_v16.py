from pathlib import Path
import subprocess,json,time,traceback
r=Path(__file__).resolve().parent;b=r.parent;af=b/'af2-independent-beta-v16-20261119'
deadline=time.time()+5400
(r/'queue-status.json').write_text(json.dumps({'stage':'waiting_for_V16_AF2_and_free_L4s'}))
try:
 while time.time()<deadline:
  states=[json.loads(p.read_text()) for p in af.glob('*/status.json')]
  free=[int(x.strip()) for x in subprocess.check_output(['nvidia-smi','--query-gpu=memory.free','--format=csv,noheader,nounits'],text=True).splitlines()]
  if len(states)==6 and all(x['stage']=='complete' for x in states) and min(free)>=22000:break
  time.sleep(15)
 else:raise TimeoutError('GPU queue deadline')
 workers=[]
 for gpu,seed in [('0','1701'),('1','1702')]:
  d=r/('rfd3-seed'+seed);d.mkdir(exist_ok=True);(d/'status.json').write_text(json.dumps({'stage':'pending'}))
  with (r/('worker-'+seed+'.log')).open('w') as f:proc=subprocess.Popen(['python3','-u',str(r/'run_rfd3.py'),gpu,seed],stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
  workers.append({'gpu':gpu,'seed':seed,'pid':proc.pid})
 (r/'workers.json').write_text(json.dumps(workers,indent=2))
 with (r/'stage-pipeline.log').open('a') as f:proc=subprocess.Popen(['python3','-u',str(r/'stage_pipeline.py')],stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
 (r/'queue-status.json').write_text(json.dumps({'stage':'launched','stage_pipeline_pid':proc.pid,'workers':workers},indent=2))
except BaseException as e:
 (r/'queue-status.json').write_text(json.dumps({'stage':'failed','error':str(e),'traceback':traceback.format_exc()},indent=2));raise


from pathlib import Path
import os,subprocess,json,time,hashlib,datetime,fcntl
r=Path(__file__).resolve().parent
env=os.environ.copy()
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy']:env.pop(k,None)
def call(args):
 x=subprocess.run(['bohr','trisol']+args,env=env,capture_output=True,text=True,timeout=40)
 if x.returncode:raise RuntimeError(x.stderr[-1200:])
 return x.stdout
def classify(status,pods,log):
 stages=[line.strip() for line in log.splitlines() if line.startswith('Stage ') and ': ' in line]
 result=[('platform_status',status.get('status','unknown'),{'message':status.get('message','')})]
 if stages:result.append(('design_stage',stages[-1],{}))
 for pod in pods.get('items',[]):
  result.append(('pod_status:'+pod['name'],pod.get('status','unknown'),{'message':pod.get('status_message','')}))
 if 'Stage 1: Test Logits' in log:result.append(('compute_started','yes',{}))
 errors=[s for s in log.splitlines() if any(x in s for x in ['Traceback (most recent call last)','RESOURCE_EXHAUSTED','OutOfMemoryError','differs from reviewed','SyntaxError','ValueError','TypeError','AttributeError','CUDA_ERROR'])]
 if errors:result.append(('runtime_error',hashlib.sha256('\n'.join(errors).encode()).hexdigest(),{'lines':errors[-15:]}))
 for line in log.splitlines():
  if line.startswith('TRISOL_PROGRESS '):
   try:
    metrics=json.loads(line[len('TRISOL_PROGRESS '):]).get('metrics',{})
    if 'custom/pilot_exit_code' in metrics:
     rc=metrics['custom/pilot_exit_code']
     result.append(('compute_finished',str(rc),{'exit_code':rc}))
     if rc==0 and status.get('status')=='failed':
      result.append(('status_conflict','process_success_platform_failed',{'message':status.get('message','')}))
   except (ValueError,TypeError):pass
 if 'No accepted MPNN designs found for this trajectory.' in log:
  result.append(('scientific_screen','no_accepted_mpnn',{}))
 return result
def run():
 lock=(r/'monitor.lock').open('w')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:raise SystemExit('already running')
 seen=json.loads((r/'seen.json').read_text()) if (r/'seen.json').exists() else {}
 while True:
  jobs=json.loads((r/'jobs.json').read_text())
  for job in jobs:
   jid=job['id'];out=Path(job['run_dir']);out.mkdir(exist_ok=True,parents=True)
   try:
    status=json.loads(call(['train','get',jid,'-o','json']))
    pods=json.loads(call(['train','pods',jid,'-o','json']))
    log=''
    if pods.get('items'):
     try:log=call(['train','logs',jid,'--history','--tail','150','--instance',pods.get('log_pod_name') or pods['items'][0]['name']])
     except Exception as e:log='History log not yet available: '+str(e)
    (out/'direct-pods.json').write_text(json.dumps(pods,indent=2))
    (out/'direct-history.log').write_text(log)
    snapshot={'status':status.get('status'),'pods':pods,'checked_at':datetime.datetime.now(datetime.timezone.utc).isoformat()}
    (out/'direct-monitor-status.json').write_text(json.dumps(snapshot,indent=2))
    events=classify(status,pods,log)
    audit=out/'artifact-audit.json'
    if audit.exists():
     content=audit.read_text()
     events.append(('artifacts_ready',hashlib.sha256(content.encode()).hexdigest(),json.loads(content)))
    for kind,value,data in events:
     key=jid+':'+kind
     if seen.get(key)!=value:
      event={'job_id':jid,'kind':kind,'value':value,'time':snapshot['checked_at'],'data':data}
      with (r/'events.jsonl').open('a') as f:f.write(json.dumps(event,ensure_ascii=False)+'\n');f.flush();os.fsync(f.fileno())
      seen[key]=value
   except Exception as e:
    with (r/'errors.log').open('a') as f:f.write(str(e)+'\n')
  locals_path=r/'locals.json'
  for local in (json.loads(locals_path.read_text()) if locals_path.exists() else []):
   out=Path(local['run_dir']);status_path=out/'status.json'
   if not status_path.exists():continue
   try:
    local_state=json.loads(status_path.read_text())
    events=[('local_worker_state',local_state.get('stage','unknown'),local_state)]
    if local_state.get('sequence_id'):events.append(('local_sequence',local_state['sequence_id'],local_state))
    if local_state.get('stage')=='failed':events.append(('runtime_error',str(local_state.get('error')),local_state))
    pid_path=out/'pid.txt'
    if pid_path.exists() and not Path('/proc/'+pid_path.read_text().strip()).exists() and local_state.get('stage') not in ['complete','failed']:
     events.append(('local_worker_missing',pid_path.read_text().strip(),local_state))
    for kind,value,data in events:
     key=local['id']+':'+kind
     if seen.get(key)!=value:
      event={'job_id':local['id'],'kind':kind,'value':value,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'data':data}
      with (r/'events.jsonl').open('a') as stream:stream.write(json.dumps(event,ensure_ascii=False)+'\n');stream.flush();os.fsync(stream.fileno())
      seen[key]=value
   except Exception as e:
    with (r/'errors.log').open('a') as stream:stream.write('local monitor: '+str(e)+'\n')
  tmp=r/'seen.tmp';tmp.write_text(json.dumps(seen));tmp.replace(r/'seen.json')
  tmp=r/'heartbeat.tmp';tmp.write_text(json.dumps({'pid':os.getpid(),'time':datetime.datetime.now(datetime.timezone.utc).isoformat()}));tmp.replace(r/'heartbeat.json')
  time.sleep(30)
if __name__=='__main__':run()

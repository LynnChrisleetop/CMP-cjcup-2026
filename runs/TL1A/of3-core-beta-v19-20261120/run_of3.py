from pathlib import Path
import json,datetime,traceback,hashlib,subprocess,sys,time,requests
sys.path.insert(0,'/pyg-vepfs/public/qlw/openfold3')
from of3_cli.complex import ComplexClient,load_request
from of3_cli.api import check_health
r=Path(__file__).resolve().parent
def state(stage,**kw):
 f=r/'status.tmp';f.write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2));f.replace(r/'status.json')
def wait_existing(c,jid):
 deadline=time.monotonic()+7200
 while time.monotonic()<deadline:
  try:return c.wait(jid,timeout=max(1,int(deadline-time.monotonic())),poll_secs=10)
  except requests.RequestException as e:
   response=getattr(e,'response',None)
   if response is not None and response.status_code not in (429,500,502,503,504):raise
   state('retrying_status',job_id=jid,error=str(e),retry_delay_seconds=30)
   print('Transient status connection failure; preserving job',jid,flush=True)
   time.sleep(30)
 raise TimeoutError('Existing OF3 job status unavailable after bounded two-hour recovery')
try:
 c=ComplexClient()
 items=json.loads((r/'selection.json').read_text());done=[]
 for item in items:
  name=item['id'];body=load_request(str(r/(name+'.json')))
  assert all(hashlib.sha256(ch['msa_a3m'].encode()).hexdigest()=='5430628b200b8395cfc37cd31f90aa6c0890f4dc4a6fc2f8881f5e8ad9450ab0' for ch in body['chains'][:3])
  assert [len(ch['sequence']) for ch in body['chains']]==[180,180,180,80]
  sp=r/(name+'.submission.json')
  if sp.exists():job=json.loads(sp.read_text())
  else:
   health=check_health()
   assert health.get('code_commit')=='source-sha256:a0f267b02688aeb1e854018d279ae52222a9cf5b99de6b54ed0cb42ca5574e23', 'Backend revision changed; stop mixed-version panel'
   assert health.get('model')=='openbind-2025-06-30-174k'
   (r/(name+'.backend-health.json')).write_text(json.dumps(health,indent=2))
   state('submitting',sequence_id=name)
   job=c.submit(body);sp.write_text(json.dumps(job,indent=2))
  jid=job['job_id']
  if (r/(name+'.manifest.json')).exists():
   done.append({'id':name,'job_id':jid,'manifest_file':name+'.manifest.json'})
   continue
  state('running',sequence_id=name,job_id=jid,completed=len(done))
  print(name,jid,job.get('warnings',[]),flush=True)
  result=wait_existing(c,jid)
  (r/(name+'.server-status.json')).write_text(json.dumps(result,indent=2))
  if result['status']!='completed':raise RuntimeError(str(result.get('error_message') or result['status']))
  manifest=c.download(jid,str(r/'results'))
  (r/(name+'.manifest.json')).write_text(json.dumps(manifest,indent=2))
  subprocess.run(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/bindcraft-env/bin/python',str(r/'analyze_of3.py')],check=True)
  done.append({'id':name,'job_id':jid,'manifest_file':name+'.manifest.json'})
  (r/'completed.json').write_text(json.dumps(done,indent=2))
 files=[f for f in (r/'results').rglob('*') if f.is_file()]
 (r/'results-SHA256SUMS').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f.relative_to(r/'results'))+'\n' for f in files))
 state('complete',jobs=done,files=len(files))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

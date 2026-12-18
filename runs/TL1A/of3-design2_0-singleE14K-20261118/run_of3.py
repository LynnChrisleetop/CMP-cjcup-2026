from pathlib import Path
import json,datetime,traceback,hashlib,subprocess
from of3_cli.complex import ComplexClient,load_request
r=Path(__file__).resolve().parent
def state(stage,**kw):
 f=r/'status.tmp';f.write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2));f.replace(r/'status.json')
try:
 c=ComplexClient()
 items=json.loads((r/'selection.json').read_text());done=[]
 for item in items:
  name=item['id'];body=load_request(str(r/(name+'.json')))
  sp=r/(name+'.submission.json')
  if sp.exists():job=json.loads(sp.read_text())
  else:
   state('submitting',sequence_id=name)
   job=c.submit(body);sp.write_text(json.dumps(job,indent=2))
  jid=job['job_id'];state('running',sequence_id=name,job_id=jid,completed=len(done))
  print(name,jid,job.get('warnings',[]),flush=True)
  result=c.wait(jid,timeout=7200,poll_secs=10)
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

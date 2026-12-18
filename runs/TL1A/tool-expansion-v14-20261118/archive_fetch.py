
from pathlib import Path
import json,time,subprocess,hashlib
import a100_rpc as a
r=Path(__file__).resolve().parent;deadline=time.time()+1800
while time.time()<deadline:
 d=json.loads(a.call(['train','checkpoint','list',a.job,'-o','json']))
 rows=[x for x in d['items'] if x['name']=='checkpoint-0001']
 if rows and rows[0]['status']=='ready':
  c=rows[0];break
 if rows and rows[0]['status']=='failed':raise RuntimeError('checkpoint archive failed')
 (r/'archive-fetch-status.json').write_text(json.dumps({'stage':'waiting_for_archive','checkpoint':rows[0]['status'] if rows else 'not_discovered'}))
 time.sleep(30)
else:raise RuntimeError('archive readiness deadline')
(r/'archive-checkpoint.json').write_text(json.dumps(c,indent=2))
out=r/'artifacts';out.mkdir(exist_ok=True)
(r/'archive-fetch-status.json').write_text(json.dumps({'stage':'downloading','checkpoint':c['id']}))
with (r/'archive-download.log').open('w') as log:
 subprocess.run(['bohr','trisol','train','checkpoint','download',a.job,c['id'],'-o',str(out),'--concurrency','8'],env=a.env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=1800)
manifest=out/'CHECKSUMS.json'
assert manifest.exists(),list(out.iterdir())
rows=json.loads(manifest.read_text());errors=[]
for x in rows:
 f=out/x['path']
 if not f.exists():errors.append(x['path']+': missing');continue
 h=hashlib.sha256()
 with f.open('rb') as src:
  for data in iter(lambda:src.read(8*1024*1024),b''):h.update(data)
 if f.stat().st_size!=x['bytes'] or h.hexdigest()!=x['sha256']:errors.append(x['path']+': checksum mismatch')
assert (out/'COMPLETE').exists()
verification={'files_checked':len(rows),'bytes_checked':sum(x['bytes'] for x in rows),'errors':errors,'complete_marker':True,'checkpoint_id':c['id']}
(r/'artifact-verification.json').write_text(json.dumps(verification,indent=2))
assert not errors,errors
(r/'archive-fetch-status.json').write_text(json.dumps({'stage':'complete',**verification}))
print('archive downloaded and verified',verification,flush=True)

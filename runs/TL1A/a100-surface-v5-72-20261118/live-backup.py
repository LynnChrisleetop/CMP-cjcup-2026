
from pathlib import Path
import os,subprocess,json,time,hashlib,base64,zlib,datetime
r=Path(__file__).resolve().parent
out=r/'live-stage-snapshots';out.mkdir(exist_ok=True)
env=os.environ.copy()
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy']:env.pop(k,None)
job=(r/'job-id.txt').read_text().strip()
remote='/trisol/output/checkpoint-0001/stage-snapshots'
def call(code):
 x=subprocess.run(['bohr','trisol','train','exec',job,'--','/opt/bindcraft-env/bin/python','-c',code],env=env,capture_output=True,text=True,timeout=60)
 if x.returncode or 'exit_code: 0' not in x.stdout:raise RuntimeError(x.stderr[-500:]+x.stdout[-300:])
 return x.stdout
def backup():
 manifest=call("from pathlib import Path\nimport hashlib,json\nr=Path("+repr(remote)+")\nprint('MANIFEST '+json.dumps({str(p.relative_to(r)):{'sha':hashlib.sha256(p.read_bytes()).hexdigest(),'size':p.stat().st_size} for p in r.rglob('*') if p.is_file()}))")
 hashes=json.loads(next(s[9:] for s in manifest.splitlines() if s.startswith('MANIFEST ')))
 copied=0
 deferred=[]
 for name,info in hashes.items():
  sha=info["sha"]
  if info["size"]>750000:
   deferred.append({"name":name,"bytes":info["size"],"reason":"Full archive download avoids remote command output truncation."})
   continue
  assert not Path(name).is_absolute() and '..' not in Path(name).parts
  dest=out/name
  dest.parent.mkdir(parents=True,exist_ok=True)
  if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest()==sha:continue
  code="from pathlib import Path\nimport zlib,base64,hashlib\nb=Path("+repr(remote+'/'+name)+").read_bytes()\ns=base64.b64encode(zlib.compress(b)).decode()\nprint('BEGIN '+hashlib.sha256(b).hexdigest())\nfor i in range(0,len(s),2000):print(s[i:i+2000])\nprint('END')"
  lines=call(code).splitlines();start=next(i for i,s in enumerate(lines) if s.startswith('BEGIN '));end=lines.index('END')
  data=zlib.decompress(base64.b64decode(''.join(lines[start+1:end])))
  actual=hashlib.sha256(data).hexdigest();assert actual==lines[start].split()[1]
  tmp=out/(name+'.transfer');tmp.write_bytes(data);tmp.replace(dest);copied+=1
 status={'checked_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),'files':len(hashes),'copied':copied,'deferred_to_archive':deferred,'destination':str(out),'note':'Per-file verified live snapshots, not an atomic ensemble checkpoint.'}
 (r/'live-backup-status.json').write_text(json.dumps(status,indent=2))
 return status
if __name__=='__main__':
 while True:
  try:print(json.dumps(backup()),flush=True)
  except Exception as e:
   print('backup deferred: '+str(e),flush=True)
   # Final archive worker is responsible for complete output after pod exits.
   statuspath=r/'direct-monitor-status.json'
   if statuspath.exists() and json.loads(statuspath.read_text()).get('status') in ['failed','succeeded','canceled']:break
  time.sleep(120)

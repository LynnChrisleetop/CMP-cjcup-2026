from pathlib import Path
import urllib.request,hashlib,json,time
r=Path(__file__).resolve().parent;b=r.parents[5];d=b/'opt/cjcup-toolkit-v14/checkpoints';d.mkdir(exist_ok=True)
url='https://files.ipd.uw.edu/pub/rfd3/rfd3_foundry_2025_12_01_remapped.ckpt'
f=d/'rfd3_latest.ckpt'
if not f.exists():
 with urllib.request.urlopen(url,timeout=60) as src,(d/'rfd3_latest.ckpt.part').open('wb') as out:
  while True:
   x=src.read(8*1024*1024)
   if not x:break
   out.write(x)
 (d/'rfd3_latest.ckpt.part').rename(f)
h=hashlib.sha256()
with f.open('rb') as s:
 for x in iter(lambda:s.read(8*1024*1024),b''):h.update(x)
(r/'rfd3-checkpoint.json').write_text(json.dumps({'url':url,'path':str(f),'bytes':f.stat().st_size,'sha256':h.hexdigest(),'upstream_checksum_provided':False},indent=2))
print('downloaded',f.stat().st_size,flush=True)

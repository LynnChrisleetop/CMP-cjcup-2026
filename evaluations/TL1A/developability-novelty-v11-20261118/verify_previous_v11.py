from pathlib import Path
import json,hashlib
r=Path(__file__).resolve().parent;p=r.parents[2]
manifest=p/'runs/TL1A/interface-recovery-v11-20261118/SHA256SUMS'
bad=[];count=0
for line in manifest.read_text().splitlines():
 expected,name=line.split('  ',1);f=p/name;h=hashlib.sha256()
 if not f.exists():bad.append({'file':name,'reason':'missing'});continue
 with f.open('rb') as stream:
  for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
 count+=1
 if h.hexdigest()!=expected:bad.append({'file':name,'reason':'checksum mismatch'})
out={'manifest':str(manifest),'checked':count,'failures':bad,'unchanged':not bad}
(r/'previous-v11-integrity.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out),flush=True)

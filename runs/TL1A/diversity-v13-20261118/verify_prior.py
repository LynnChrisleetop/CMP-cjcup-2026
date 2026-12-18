from pathlib import Path
import hashlib,json
r=Path(__file__).resolve().parent;p=r.parents[2]
def digest(f):
 h=hashlib.sha256()
 with f.open('rb') as s:
  for b in iter(lambda:s.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
records=[]
for file in [p/'runs/TL1A/interface-consensus-v12-20261118/SHA256SUMS',p/'runs/TL1A/interface-recovery-v11-20261118/SHA256SUMS',p/'evaluations/TL1A/developability-novelty-v11-20261118/SHA256SUMS']:
 failed=[];count=0
 for line in file.read_text().splitlines():
  h,name=line.split('  ',1);f=p/name
  if not f.exists() or digest(f)!=h:failed.append(name)
  count+=1
 records.append({'manifest':str(file),'checked_files':count,'failures':failed})
out={'unchanged':all(not x['failures'] for x in records),'records':records}
(r/'prior-integrity.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
assert out['unchanged']

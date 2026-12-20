import pathlib,json,hashlib,os,time
r=pathlib.Path(__file__).parent.parent;m=r/'migration';src=r/'opt/competition-migration-20261116/evidence/source-manifest.jsonl'
count=0;total=0;missing=[];mismatch=[];links=[];start=time.time();cache={}
with src.open() as f:
 for line in f:
  item=json.loads(line);p=r/item['path']
  if item['type']=='file':
   if not p.is_file() or p.is_symlink():missing.append(item['path']);continue
   s=p.stat();key=(s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)
   if key not in cache:
    h=hashlib.sha256()
    with p.open('rb') as fin:
     for b in iter(lambda:fin.read(4*1024*1024),b''):h.update(b)
    cache[key]=h.hexdigest()
   if s.st_size!=item['bytes'] or cache[key]!=item['sha256']:mismatch.append(item['path'])
   count+=1;total+=s.st_size
   if count%2000==0:(m/'verify-progress.json').write_text(json.dumps({'files':count,'bytes':total,'elapsed_seconds':time.time()-start}))
  elif item['type']=='symlink':
   if not p.is_symlink():missing.append(item['path'])
   elif os.readlink(p)!=item['target']:mismatch.append(item['path'])
   else:links.append(item)
  elif item['type']=='directory' and not p.is_dir():missing.append(item['path'])
report={'files_checked':count,'bytes_checked':total,'symlinks_checked':len(links),'missing':missing,'mismatch':mismatch,'elapsed_seconds':time.time()-start,'passed':not missing and not mismatch}
(m/'verification.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report),flush=True)

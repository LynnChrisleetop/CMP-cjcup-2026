
from pathlib import Path
import argparse,concurrent.futures,subprocess,json,hashlib,zipfile,time
p=argparse.ArgumentParser();p.add_argument('--dest',type=Path,required=True);p.add_argument('--report',type=Path,required=True);a=p.parse_args()
url='https://huggingface.co/datasets/LevinHarness/rfdiffusion3-assets/resolve/d67069556d40548f83fae78a7b2ef1ca096435d6/models/weight/rfd3_latest.ckpt'
total=2690316669;chunk=32*1024*1024
parts=a.dest.parent/(a.dest.name+'.chunks');parts.mkdir(parents=True,exist_ok=True)
def fetch(i):
 start=i*chunk;end=min(total,start+chunk)-1;f=parts/f'{i:04d}.part'
 if f.exists() and f.stat().st_size==end-start+1:return i
 cmd=['curl','-4','--noproxy','*','--fail','--location','--silent','--show-error','--retry','3','--connect-timeout','15','--max-time','600','--range',f'{start}-{end}',url,'-o',str(f)]
 subprocess.run(cmd,check=True,timeout=2500)
 assert f.stat().st_size==end-start+1,(i,f.stat().st_size,end-start+1)
 return i
count=(total+chunk-1)//chunk;t=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
 for n,i in enumerate(pool.map(fetch,range(count)),1):
  print('chunks',n,count,flush=True)
temp=a.dest.with_suffix('.assembling')
h=hashlib.sha256()
with temp.open('wb') as out:
 for i in range(count):
  with (parts/f'{i:04d}.part').open('rb') as f:
   for data in iter(lambda:f.read(8*1024*1024),b''):out.write(data);h.update(data)
assert temp.stat().st_size==total
assert h.hexdigest()=='9b3f85923e0d51e9453e15cdd2f8c666e7ce096a60577f57d11bbc54ae6d67c1'
with zipfile.ZipFile(temp) as z:
 bad=z.testzip();assert bad is None,bad
 entries=len(z.infolist())
temp.replace(a.dest)
a.report.write_text(json.dumps({'url':url,'path':str(a.dest),'bytes':total,'sha256':h.hexdigest(),'zip_crc_verified':True,'zip_entries':entries,'seconds':time.time()-t,'upstream_checksum_provided':False,'mirror_checksum_verified':True,'mirror_is_not_official':True,'original_url':'https://files.ipd.uw.edu/pub/rfd3/rfd3_foundry_2025_12_01_remapped.ckpt'},indent=2))
print('VERIFIED',total,h.hexdigest(),flush=True)

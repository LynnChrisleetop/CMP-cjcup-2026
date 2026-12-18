from pathlib import Path
import urllib.request,subprocess,concurrent.futures,hashlib,json,os,signal
r=Path(__file__).resolve().parent
w=r/'checkpoints';w.mkdir(exist_ok=True)
meta=[('boltzgen1_diverse.ckpt',1930847192,'360af8bd6e59527ff6ec25dd81253967f3bd3567d200053b10680634751f8e3c'),('boltzgen1_adherence.ckpt',1930858014,'ac7078b3dc13064c68e0c3fd542e5bc538c33558bf6607f65e499eb336ca5e5d'),('boltzgen1_ifold.ckpt',12582656,'dd4cf108c94471bdc3a326b7b180fa3854dc019110fae780208c30b50bd56578'),('boltz2_conf_final.ckpt',2087255089,'525a51ef306da7282a54d23a4a5b91212fc60d0ff6b23b56dd6351de3b387530')]
(r/'checkpoint-manifest.json').write_text(json.dumps(meta,indent=2))
tasks=[];block=8*1024*1024
for name,size,sha in meta:
 req=urllib.request.Request('https://huggingface.co/boltzgen/boltzgen-1/resolve/main/'+name,method='HEAD')
 with urllib.request.urlopen(req,timeout=30) as response:url=response.geturl()
 parts=w/(name+'.parts');parts.mkdir(exist_ok=True)
 for start in range(0,size,block):tasks.append((url,parts/str(start),start,min(size,start+block)-1))
def download(t):
 url,p,start,end=t
 if p.exists() and p.stat().st_size==end-start+1:return
 subprocess.run(['curl','--noproxy','*','-f','-L','--retry','3','--max-time','120','--range',str(start)+'-'+str(end),'-sS','-o',str(p),url],check=True,stderr=subprocess.DEVNULL)
 assert p.stat().st_size==end-start+1,p
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 for i,_ in enumerate(ex.map(download,tasks)):
  if i%50==0:print('chunks',i+1,'/',len(tasks),flush=True)
for name,size,sha in meta:
 h=hashlib.sha256()
 with (w/name).open('wb') as out:
  for start in range(0,size,block):
   b=(w/(name+'.parts')/str(start)).read_bytes();h.update(b);out.write(b)
 assert h.hexdigest()==sha,name
 print('VERIFIED',name,flush=True)
if not (r/'outputs/steps.yaml').exists():
 p=r/'run_pilot.py';s=p.read_text()
 s=s.replace("'--steps','design','inverse_folding'","'--design_checkpoints',str(r/'checkpoints/boltzgen1_diverse.ckpt'),str(r/'checkpoints/boltzgen1_adherence.ckpt'),'--inverse_fold_checkpoint',str(r/'checkpoints/boltzgen1_ifold.ckpt'),'--folding_checkpoint',str(r/'checkpoints/boltz2_conf_final.ckpt'),'--steps','design','inverse_folding'")
 p.write_text(s)
 pid=int((r/'pid.txt').read_text())
 if Path('/proc/'+str(pid)).exists():
  assert b'run_pilot.py' in Path('/proc/'+str(pid)+'/cmdline').read_bytes()
  os.killpg(pid,signal.SIGTERM)
 f=(r/'run.log').open('a');f.write('\nUsing verified local checkpoint files.\n');f.flush()
 a=subprocess.Popen(['python3',str(p)],stdout=f,stderr=f,start_new_session=True,cwd=r)
 (r/'pid.txt').write_text(str(a.pid));print('RESTARTED_WORKER',a.pid,flush=True)
else:print('Pipeline already configured; retained running worker.',flush=True)

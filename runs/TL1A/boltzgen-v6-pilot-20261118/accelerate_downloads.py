from pathlib import Path
import urllib.request,json,subprocess,concurrent.futures,hashlib,os,signal,time,traceback
r=Path(__file__).resolve().parent
w=r/'wheels';w.mkdir(exist_ok=True)
names={'nvidia-cudnn-cu12','nvidia-cusparse-cu12','nvidia-cusolver-cu12','nvidia-cusparselt-cu12','nvidia-cufft-cu12','nvidia-curand-cu12','nvidia-cublas-cu12','nvidia-nccl-cu12','triton','biotite','llvmlite','scipy'}
op=urllib.request.build_opener(urllib.request.ProxyHandler({}))
meta=[]
for line in (r/'requirements.lock').read_text().splitlines():
 if '==' not in line or line.startswith(' '):continue
 name,version=line.split('==')
 if name not in names:continue
 d=json.load(op.open('https://pypi.org/pypi/'+name+'/'+version+'/json',timeout=20))
 opts=[x for x in d['urls'] if x['filename'].endswith('.whl') and 'x86_64' in x['filename'] and 'manylinux' in x['filename'] and ('cp312-' in x['filename'] or 'py3-none-' in x['filename'])]
 assert opts,(name,version)
 x=opts[0];meta.append(x)
(r/'wheel-download-manifest.json').write_text(json.dumps(meta,indent=2))
tasks=[]
block=8*1024*1024
for x in meta:
 dst=w/x['filename']
 if dst.exists() and hashlib.sha256(dst.read_bytes()).hexdigest()==x['digests']['sha256']:continue
 parts=w/(x['filename']+'.parts');parts.mkdir(exist_ok=True)
 for start in range(0,x['size'],block):
  end=min(start+block,x['size'])-1
  tasks.append((x,parts/str(start),start,end))
def download(t):
 x,p,start,end=t
 if p.exists() and p.stat().st_size==end-start+1:return
 url=x['url'].replace('https://files.pythonhosted.org','https://pypi.tuna.tsinghua.edu.cn')
 subprocess.run(['curl','--noproxy','*','-f','-L','--retry','3','--max-time','90','--range',str(start)+'-'+str(end),'-sS','-o',str(p),url],check=True)
 assert p.stat().st_size==end-start+1,(p,p.stat().st_size)
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 for i,_ in enumerate(ex.map(download,tasks)):
  if i%20==0:print('chunks',i+1,'/',len(tasks),flush=True)
for x in meta:
 dst=w/x['filename']
 if dst.exists() and hashlib.sha256(dst.read_bytes()).hexdigest()==x['digests']['sha256']:continue
 with dst.open('wb') as out:
  for start in range(0,x['size'],block):out.write((w/(x['filename']+'.parts')/str(start)).read_bytes())
 assert hashlib.sha256(dst.read_bytes()).hexdigest()==x['digests']['sha256'],dst
 print('VERIFIED',x['filename'],flush=True)
p=r/'install_environment.py'
s=p.read_text()
old="subprocess.run(['/root/.local/bin/uv','pip','install'"
lines=s.splitlines()
for i,line in enumerate(lines):
 if old in line:
  lines[i]=" subprocess.run(['/root/.local/bin/uv','pip','install','--index-url','https://pypi.tuna.tsinghua.edu.cn/simple','--python',str(prefix/'bin/python'),'-r',str(r/'requirements.lock')]+[str(p) for p in sorted((r/'wheels').glob('*.whl'))],env=env,check=True)"
p.write_text('\n'.join(lines)+'\n')
pid=int((r/'install.pid').read_text())
if Path('/proc/'+str(pid)).exists():
 assert b'install_environment.py' in Path('/proc/'+str(pid)+'/cmdline').read_bytes()
 os.killpg(pid,signal.SIGTERM)
f=(r/'install.log').open('a')
f.write('\nInstalling SHA256-verified local wheels after accelerated segmented download.\n');f.flush()
a=subprocess.Popen(['python3',str(p)],stdout=f,stderr=f,start_new_session=True,cwd=r)
(r/'install.pid').write_text(str(a.pid))
print('RESTARTED_INSTALLER',a.pid,flush=True)

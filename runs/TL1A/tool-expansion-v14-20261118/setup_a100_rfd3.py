from pathlib import Path
import subprocess,os,urllib.request,hashlib,json
r=Path('/trisol/output');v=r/'modern-env';env=os.environ.copy()
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy','PIP_PROXY']:env.pop(k,None)
env.update(PIP_CONFIG_FILE='/dev/null',UV_CACHE_DIR=str(r/'uv-cache'),UV_HTTP_TIMEOUT='300')
cmd=['/opt/mamba/bin/uv','pip','install','--python',str(v/'bin/python'),'--index-url','https://pypi.tuna.tsinghua.edu.cn/simple','--constraint','/trisol/output/runtime-constraints.txt','rc-foundry[rfd3] @ https://github.com/RosettaCommons/foundry/archive/0d0b0ba44fab7ca76aa4b625c014ce5964c7d284.tar.gz']
subprocess.run(cmd,env=env,check=True,timeout=1800)
d=r/'checkpoints';d.mkdir(exist_ok=True);f=d/'rfd3_latest.ckpt'
op=urllib.request.build_opener(urllib.request.ProxyHandler({}))
with op.open('https://files.ipd.uw.edu/pub/rfd3/rfd3_foundry_2025_12_01_remapped.ckpt',timeout=120) as source,f.open('wb') as out:
 while True:
  x=source.read(8*1024*1024)
  if not x:break
  out.write(x)
assert hashlib.sha256(f.read_bytes()).hexdigest()=='a7cf4e0e39909ab602f98f56ee9804ba5ce41ceac36527c077fe73742b1df6bc'
print('RFD3 weights verified',f.stat().st_size,flush=True)
subprocess.run([str(v/'bin/rfd3'),'--help'],env=env,check=True)

from pathlib import Path
import subprocess,os,json,datetime,traceback
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
prefix=base/'opt/boltzgen-v6-env'
env=os.environ.copy()
env.update(UV_CACHE_DIR=str(base/'cache/boltzgen-v6/uv'),UV_PYTHON_INSTALL_DIR=str(base/'cache/boltzgen-v6/python'),TMPDIR=str(r/'tmp'),HF_HOME=str(base/'cache/boltzgen-v6/huggingface'))
for n in ['tmp']:(r/n).mkdir(exist_ok=True)
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy']:env.pop(k,None)
def state(stage,**kw):(r/'install-status.json').write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 state('creating_environment')
 if not (prefix/'bin/python').exists():subprocess.run(['/root/.local/bin/uv','venv','--python','/usr/bin/python3.12',str(prefix)],env=env,check=True)
 state('installing')
 subprocess.run(['/root/.local/bin/uv','pip','install','--index-url','https://pypi.tuna.tsinghua.edu.cn/simple','--python',str(prefix/'bin/python'),'-r',str(r/'requirements.lock')]+[str(p) for p in sorted((r/'wheels').glob('*.whl'))],env=env,check=True)
 state('verifying')
 subprocess.run([str(prefix/'bin/python'),'-c','import torch; print(torch.__version__,torch.version.cuda,torch.cuda.is_available()); print((torch.ones(8,device="cuda")*2).sum().item()); import boltzgen; print("BOLTZGEN_IMPORT_OK")'],env=env,check=True)
 x=subprocess.run(['/root/.local/bin/uv','pip','freeze','--python',str(prefix/'bin/python')],env=env,capture_output=True,text=True,check=True)
 (r/'environment-freeze.txt').write_text(x.stdout)
 state('complete',environment=str(prefix))
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

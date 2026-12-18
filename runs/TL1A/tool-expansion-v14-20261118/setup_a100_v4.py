from pathlib import Path
import subprocess,os,sys,shutil,json
r=Path('/trisol/output');env=os.environ.copy();env.update(UV_CACHE_DIR=str(r/'uv-cache'),UV_LINK_MODE='copy',UV_HTTP_TIMEOUT='300',UV_PYTHON_INSTALL_DIR=str(r/'python'))
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy']:env.pop(k,None)
env['PIP_CONFIG_FILE']='/dev/null';env.pop('PIP_PROXY',None)
def call(a): print('RUN',a[:5],flush=True);subprocess.run(a,env=env,check=True,timeout=1800)
uv=shutil.which('uv')
if not uv:
 call([sys.executable,'-m','pip','install','uv','--index-url','https://pypi.tuna.tsinghua.edu.cn/simple']);uv=shutil.which('uv')
v=r/'modern-env'
assert (v/'bin/python').exists()
call([uv,'pip','install','--python',str(v/'bin/python'),'--index-url','https://pypi.tuna.tsinghua.edu.cn/simple',json.loads((r/'torch-url.json').read_text())])
call([uv,'pip','install','--python',str(v/'bin/python'),'--index-url','https://pypi.tuna.tsinghua.edu.cn/simple','esm==3.4.3','transformers==5.21.0','accelerate'])
call([str(v/'bin/python'),'-c',"import torch,transformers,esm;from esm.models.esmfold2 import ESMFold2InputBuilder;from transformers import EsmFold2Model;print(torch.__version__,transformers.__version__,torch.cuda.get_device_name())"])
(r/'checkpoint-0001/esm-runtime-ready.json').write_text(json.dumps({'python':str(v/'bin/python'),'torch':'2.11.0+cu128','esm':'3.4.3','transformers':'5.21.0'}))

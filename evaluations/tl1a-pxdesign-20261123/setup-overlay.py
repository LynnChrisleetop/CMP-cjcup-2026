from pathlib import Path
import os,subprocess
w=Path(__file__).resolve().parent
base=w.parents[1].parents[2]
old=base/'opt/boltzgen-v6-env/lib/python3.12/site-packages'
py='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12'
uv='/root/.local/bin/uv'
overlay=w/'overlay'
env=dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,[w/'source',overlay,old])),UV_CACHE_DIR=str(w/'overlay-cache'),UV_HTTP_TIMEOUT='60')
def run(args):
 print(args,flush=True);subprocess.run(args,cwd=w/'source',env=env,check=True)
run([uv,'pip','install','--python',py,'--target',str(overlay),'--no-deps','git+https://github.com/bytedance/Protenix.git@v0.5.0+pxd','git+https://github.com/bytedance/PXDesignBench.git@v0.1.2','modelcif==0.7','ihm','optree','ml_collections','icecream','colorama','executing','asttokens','natsort','dm-tree','transformers==4.51.3','tokenizers','regex','safetensors','huggingface_hub<1','yacs','protobuf','packaging'])
run([py,'-c',"import torch;from pxdesign.runner import inference; print(torch.__version__,torch.cuda.get_device_name())"])
(w/'OVERLAY_OK').touch()

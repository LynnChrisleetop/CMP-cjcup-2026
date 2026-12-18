from pathlib import Path
import os,subprocess
w=Path(__file__).resolve().parent
base=w.parents[1].parents[2]
old=base/'opt/boltzgen-v6-env/lib/python3.12/site-packages'
py='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12'
uv='/root/.local/bin/uv'
overlay=w/'overlay-fast'
overlay.mkdir(exist_ok=True)
paths=list((w/'overlay-cache/git-v0/checkouts').glob('*/*'))
for package in ('protenix','pxdbench'):
 source=next(q/package for q in paths if (q/package).is_dir())
 if not (overlay/package).exists():(overlay/package).symlink_to(source,target_is_directory=True)
env=dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,[w/'source',overlay,old])),UV_CACHE_DIR=str(w/'overlay-fast-cache'),UV_HTTP_TIMEOUT='25',UV_HTTP_RETRIES='1',UV_CONCURRENT_DOWNLOADS='12',UV_INDEX_URL='https://mirrors.aliyun.com/pypi/simple/')
def run(args):
 print(args,flush=True);subprocess.run(args,cwd=w/'source',env=env,check=True)
run([uv,'pip','install','--python',py,'--target',str(overlay),'--no-deps','modelcif==0.7','ihm','optree','ml_collections','absl-py','icecream','colorama','executing','asttokens','natsort','dm-tree','yacs','protobuf'])
run([py,'-c',"import torch;from pxdesign.runner import inference; print(torch.__version__,torch.cuda.get_device_name())"])
(w/'OVERLAY_FAST_OK').touch()

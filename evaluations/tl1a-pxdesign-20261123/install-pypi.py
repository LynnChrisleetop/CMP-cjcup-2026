from pathlib import Path
import subprocess,os
w=Path(__file__).resolve().parent
s=w/'source'
uv='/root/.local/bin/uv'
env=dict(os.environ,UV_CACHE_DIR=str(w/'uv-cache'),UV_HTTP_TIMEOUT='120',UV_HTTP_RETRIES='4')
def run(args):
 print(args,flush=True);subprocess.run(args,cwd=s,env=env,check=True)
if not (w/'venv/bin/python').exists():run([uv,'venv','--python','/usr/bin/python3.10',str(w/'venv')])
py=str(w/'venv/bin/python')
run([uv,'pip','install','--python',py,'torch==2.3.1'])
run([uv,'pip','install','--python',py,'torch==2.3.1','git+https://github.com/bytedance/Protenix.git@v0.5.0+pxd','numpy==1.26.3','biotite==1.0.1','modelcif==0.7','optree','scikit-learn-extra','icecream','ipdb','wandb','matplotlib==3.9.2','fair-esm','posix_ipc','transformers==4.51.3','dm-haiku==0.0.13','optax==0.2.5','natsort','dm-tree','einops','jax==0.4.29','click','PyYaml'])
run([uv,'pip','install','--python',py,'--no-deps','git+https://github.com/bytedance/PXDesignBench.git@v0.1.2','git+https://github.com/sokrypton/ColabDesign.git','-e',str(s)])
run([str(w/'venv/bin/pxdesign'),'infer','--help'])
(w/'INSTALL_OK').touch()

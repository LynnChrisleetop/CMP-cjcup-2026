from pathlib import Path
import subprocess,os,json
b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116');r=b/'personal/DPcompetition/changjiang-cup-2026/runs/TL1A/tool-expansion-v14-20261118'
src=Path('/pyg-vepfs/public/lyl/syn-aster/volcano_backend/nf-pipelines/tools/esmfold2/.venv');v=b/'opt/cjcup-toolkit-v14/modern-reuse-env'
env=os.environ.copy();env.update(UV_CACHE_DIR='/pyg-vepfs/public/qlw/.uv-cache',UV_LINK_MODE='copy',UV_HTTP_TIMEOUT='600',TMPDIR='/pyg-vepfs/public/qlw/tmp/cjcup-v14')
if not v.exists():
 (r/'modern-env-status.json').write_text(json.dumps({'stage':'copy_existing_runtime_readonly_source','source':str(src)}))
 subprocess.run(['cp','-a','--reflink=auto',str(src),str(v)],check=True,timeout=600)
(r/'modern-env-status.json').write_text(json.dumps({'stage':'upgrade_in_isolated_copy','python':str(v/'bin/python')}))
cmd=['uv','pip','install','--python',str(v/'bin/python'),'--index-url','https://pypi.tuna.tsinghua.edu.cn/simple','esm==3.4.3','transformers==5.21.0',str(b/'opt/cjcup-toolkit-v14/Foundry')+'[rfd3]']
x=subprocess.run(cmd,env=env,timeout=1800)
(r/'modern-env-status.json').write_text(json.dumps({'stage':'installed' if x.returncode==0 else 'failed','returncode':x.returncode,'python':str(v/'bin/python')}));assert x.returncode==0

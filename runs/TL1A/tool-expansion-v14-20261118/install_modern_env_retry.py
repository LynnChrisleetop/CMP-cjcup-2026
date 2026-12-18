from pathlib import Path
import subprocess,os,json,datetime
b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116');r=b/'personal/DPcompetition/changjiang-cup-2026/runs/TL1A/tool-expansion-v14-20261118';v=b/'opt/cjcup-toolkit-v14/modern-env'
env=os.environ.copy();env.update(UV_CACHE_DIR='/pyg-vepfs/public/qlw/.uv-cache',UV_LINK_MODE='copy',UV_HTTP_TIMEOUT='600',UV_HTTP_RETRIES='4',TMPDIR='/pyg-vepfs/public/qlw/tmp/cjcup-v14')
commands=[['uv','venv','--python','/pyg-vepfs/public/qlw/Nuclease-bench/mol1_20261118/env_setup/.venv/bin/python',str(v)],['uv','pip','install','--python',str(v/'bin/python'),'--index-url','https://download.pytorch.org/whl/cu128','torch==2.11.0+cu128'],['uv','pip','install','--python',str(v/'bin/python'),'esm==3.4.3','transformers==5.21.0',str(b/'opt/cjcup-toolkit-v14/Foundry')+'[rfd3]']]
for i,cmd in enumerate(commands[1:],start=1):
 (r/'modern-env-status.json').write_text(json.dumps({'stage':'install','step':i}))
 x=subprocess.run(cmd,env=env,timeout=1800)
 if x.returncode:
  (r/'modern-env-status.json').write_text(json.dumps({'stage':'failed','step':i,'returncode':x.returncode}));raise RuntimeError(cmd[:3])
(r/'modern-env-status.json').write_text(json.dumps({'stage':'installed','python':str(v/'bin/python')}))

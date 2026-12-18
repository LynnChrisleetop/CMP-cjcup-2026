
from pathlib import Path
import json
import os
import subprocess
import sys
import time

r=Path(__file__).resolve().parent
files=dict(json.loads((r/'weights-files.json').read_text()))
env_python=r/'env/bin/python'
status_file=r/'controller-status.json'
def status(stage, **details):
    status_file.write_text(json.dumps(dict(stage=stage, **details),indent=2))
    print(stage, details, flush=True)
def active(pid):
    try:
        return Path(f'/proc/{pid}/stat').read_text().split(') ',1)[1].split()[0]!='Z'
    except FileNotFoundError:
        return False
def ready_weights():
    for d in (r/'weights', r/'weights-xet'):
        if all((d/f).is_file() and (d/f).stat().st_size==n for f,n in files.items()):
            return d
    return None
end=time.monotonic()+21600
retry_download=None
while time.monotonic()<end:
    weights=ready_weights()
    deps=active(3244458)
    native=active(3019260)
    xet=active(3019663)
    if not deps:
        z=subprocess.run([str(env_python),'-c','import torch; from esm.models.esmfold2 import EsmFold2Model; assert torch.cuda.is_available()'],capture_output=True,text=True)
        if z.returncode!=0:
            (r/'runtime-preflight-error.log').write_text(z.stderr)
            status('dependency_or_cuda_preflight_failed',log='runtime-preflight-error.log')
            raise SystemExit(z.returncode)
        if weights is not None:
            break
    if weights is None and not native and not xet and (retry_download is None or not active(retry_download.pid)):
        if retry_download is not None:
            status('weight_download_incomplete')
            raise SystemExit(1)
        f=(r/'download-resume.log').open('w')
        retry_download=subprocess.Popen([sys.executable,'-u',str(r/'download_weights.py')],stdout=f,stderr=subprocess.STDOUT)
    status('awaiting_prerequisites', dependency_install_running=deps, weights_ready=weights is not None,
           expected_bytes=sum(files.values()), direct_bytes=sum(x.stat().st_size for x in (r/'weights').iterdir() if x.is_file()))
    time.sleep(45)
else:
    status('prerequisite_timeout')
    raise SystemExit(1)
status('inference_running', weights=str(weights))
env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True')
with (r/'inference.log').open('w') as f:
    z=subprocess.run([str(env_python),'-u',str(r/'run_esmfold2.py'),str(weights)],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=7200)
if z.returncode:
    status('inference_failed', returncode=z.returncode,log='inference.log')
    raise SystemExit(z.returncode)
rows=[json.loads(f.read_text()) for f in sorted((r/'predictions').glob('*/result.json'))]
assert len(rows)==4 and len({x['id'] for x in rows})==4
(r/'summary.json').write_text(json.dumps(rows,indent=2))
status('complete',results=4)

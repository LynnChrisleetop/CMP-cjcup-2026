import json
import os
import subprocess
import sys
import time
from pathlib import Path

work = Path(__file__).resolve().parent
target = sys.argv[1]
folder = work/target
if (folder/'GENERATION_COMPLETE').is_file():
    sys.exit(0)
pid_path = Path(sys.argv[2]) if len(sys.argv)>2 else None
def status(stage, **fields):
    tmp=folder/'generation-state.tmp'
    tmp.write_text(json.dumps(dict(stage=stage, **fields), indent=2)+'\n')
    tmp.replace(folder/'generation-state.json')
try:
    if pid_path:
        status('queued', dependency=str(pid_path))
        pid=pid_path.read_text().strip()
        proc=Path('/proc')/pid/'stat'
        while proc.exists() and proc.read_text().rsplit(')',1)[-1].split()[0]!='Z':
            time.sleep(5)
    status('generating', requested_scaffolds=4)
    cmd=json.loads((folder/'generation-command.json').read_text())
    site=Path(cmd[1]).parents[1]/'lib/python3.12/site-packages'
    env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',PYTHONPATH=str(site),OMP_NUM_THREADS='4',
             HF_HUB_OFFLINE='1')
    started=time.monotonic()
    with (folder/'generation.log').open('a') as stream:
        subprocess.run(cmd,cwd=folder,stdout=stream,stderr=subprocess.STDOUT,env=env,timeout=1200,check=True)
    scaffolds=sorted((folder/'outputs/intermediate_designs').glob('*.cif'))
    records=sorted((folder/'outputs/intermediate_designs_inverse_folded').glob('*.cif'))
    assert len(scaffolds)==4 and records, (len(scaffolds),len(records))
    status('complete', generated_scaffolds=len(scaffolds), inverse_folded=len(records),
           generation_seconds=round(time.monotonic()-started,2))
    (folder/'GENERATION_COMPLETE').touch()
except Exception as exc:
    status('failed', error=str(exc))
    raise

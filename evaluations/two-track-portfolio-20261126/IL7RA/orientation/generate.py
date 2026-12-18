from pathlib import Path
import json,os,subprocess,time
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
for arm in ('free-orientation','fixed-two-fragments'):
    work=r/arm
    marker=work/'generation-state.json'
    if marker.is_file() and json.loads(marker.read_text()).get('code')==0:
        continue
    cmd=json.loads((work/'generation-command.json').read_text())
    env=dict(os.environ,PYTHONPATH=str(base/'opt/boltzgen-v6-env/lib/python3.12/site-packages'),HF_HUB_OFFLINE='1',
             CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4',PYTHONDONTWRITEBYTECODE='1')
    now=time.monotonic()
    marker.write_text(json.dumps(dict(stage='running',command=cmd),indent=2)+'\n')
    with (work/'generation.log').open('a') as log:
        proc=subprocess.run(cmd,cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT)
    marker.write_text(json.dumps(dict(stage='complete' if proc.returncode==0 else 'failed',code=proc.returncode,
                  wall_s=time.monotonic()-now,command=cmd),indent=2)+'\n')
    print(arm,proc.returncode,flush=True)

from pathlib import Path
import datetime,json,os,subprocess,sys
q=Path(__file__).resolve().parent
d=q/'single_anchor'
runtime=Path('/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python')
boltzgen_python='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12'
assert runtime.is_file() and Path(boltzgen_python).is_file()
def state(stage,**fields):
    stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
    temp=q/'a100-job-status.tmp'
    temp.write_text(json.dumps(dict(stage=stage,time=stamp,pid=os.getpid(),**fields),indent=2))
    temp.replace(q/'a100-job-status.json')
try:
    for script,argv,log,env in [
        (d/'run_pilot.py',[sys.executable,'-u'],'generation.log',dict(os.environ,BOLTZGEN_PYTHON=boltzgen_python)),
        (q/'screen.py',[str(runtime),'-P','-u'],'screen.log',dict(os.environ,OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4')),
        (q/'finalize.py',[sys.executable,'-u'],'finalize.log',os.environ),
    ]:
        if log=='generation.log' and (d/'status.json').exists():
            if json.loads((d/'status.json').read_text())['stage']=='complete':
                continue
        state(log.split('.')[0])
        with (d/log).open('w') as out:
            subprocess.run([*argv,str(script),*(['single_anchor'] if log=='screen.log' else [])],cwd=d,stdout=out,stderr=subprocess.STDOUT,check=True,env=env)
    state('complete')
except Exception as exc:
    state('failed',error=str(exc))
    raise

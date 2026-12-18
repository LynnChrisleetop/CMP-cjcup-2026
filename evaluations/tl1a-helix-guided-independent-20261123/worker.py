from pathlib import Path
import json,os,subprocess,sys,time,datetime
root=Path(__file__).resolve().parent
config={'kind': 'helix_guided', 'origin': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-motif-scaffold-v2-20261122', 'stable': '/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/tl1a-helix-core-20261123', 'python': '/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'}
d=root/config['kind']
def read(path):
    try:
        return json.loads(path.read_text())
    except (FileNotFoundError,json.JSONDecodeError):
        return {}
def state(stage,**extra):
    data=dict(stage=stage,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),pid=os.getpid(),**extra)
    tmp=root/'worker-status.tmp'
    tmp.write_text(json.dumps(data,indent=2))
    tmp.replace(root/'worker-status.json')
def validated(arm):
    f=arm/'decisions.json'
    if not f.exists():
        return False
    return any(row.get('passed') and all(g['clear'] for g in row['N133']) for row in json.loads(f.read_text()))
waitfor=Path(config['origin'])
stable=Path(config['stable'])
try:
    state('waiting_for_gpu',prior=str(waitfor))
    for _ in range(420):
        if config['kind']=='contact_retained':
            prior=read(waitfor/'a100-job-status.json').get('stage')
        else:
            prior=read(waitfor/'wide_anchor/screen-status.json').get('stage')
        if prior in ('complete','failed'):
            break
        time.sleep(30)
    else:
        raise TimeoutError('prior worker has not stopped')
    if validated(stable/'helix_core'):
        state('deferred',reason='a qualified candidate was produced by the helix-core arm')
        sys.exit(0)
    if config['kind']=='helix_guided':
        assert (d/'preflight/design.cif').is_file()
        steps=[([sys.executable,'-u',str(d/'run_pilot.py')],'generation')]
    else:
        steps=[]
    steps.extend([
        ([config['python'],'-P','-u',str(root/'screen.py'),d.name],'screen'),
        ([sys.executable,'-u',str(root/'finalize.py')],'finalize'),
    ])
    env=dict(os.environ,OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4')
    for argv,step in steps:
        state(step)
        with (d/(step+'.log')).open('w') as log:
            subprocess.run(argv,cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    state('complete')
except Exception as exc:
    state('failed',error=str(exc))
    raise

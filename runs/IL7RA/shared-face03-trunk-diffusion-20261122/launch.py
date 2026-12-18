import json,os,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
t=r.parent.parent/'TL1A/esmfold2-calibration-20261120'
p='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
groups=json.loads(sys.argv[1])
for g,jobs in enumerate(groups):
    if not jobs:continue
    with (r/f'worker-{jobs[0][0]}-{g}.log').open('a') as l:
        job=subprocess.Popen(['python3',str(r/'worker.py'),p,str(t/'weights-xet'),*map(json.dumps,jobs)],cwd=r,env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(g),PYTHONPATH=str(t/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4'),start_new_session=True,stdin=subprocess.DEVNULL,stdout=l,stderr=subprocess.STDOUT)
    print(g,job.pid)


import os,subprocess,time,json
from pathlib import Path
r=Path(__file__).resolve().parent;e=r/'esmfold2-complex';old=r.parents[1]/'TL1A/esmfold2-calibration-20261120'
ep=Path('/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python')
for _ in range(240):
 a=json.loads((r/'validation-status.json').read_text())
 if a['stage']=='prediction_complete':break
 if a['stage'] in ['prediction_failed','failed']:raise RuntimeError(str(a))
 time.sleep(10)
else:raise TimeoutError('base panel')
jobs=[]
for i,seeds in enumerate([[43,45],[44]]):
 f=(r/f'esm-extra-{i}.log').open('w')
 env=dict(os.environ,CUDA_VISIBLE_DEVICES=str(i),PYTHONPATH=str(old/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4')
 cmd=' && '.join(f'ESM_SEED={n} ESM_STATUS_FILE=seed-status-{n}.json {ep} -u {e}/predict_seeds.py {old}/weights-xet interface_03' for n in seeds)
 jobs.append(subprocess.Popen(['bash','-c',cmd],cwd=r,env=env,stdout=f,stderr=subprocess.STDOUT))
(r/'esm-extra-workers.json').write_text(json.dumps([x.pid for x in jobs]))
rc=[x.wait() for x in jobs]
(r/'esm-extra-completion.json').write_text(json.dumps(rc))
assert rc==[0,0]

from pathlib import Path
import json,os,subprocess,time
a=Path(__file__).resolve().parent
d=a.parent
source=d/'fold-selected.json'
for _ in range(240):
 if source.exists():break
 time.sleep(10)
else:raise TimeoutError('PX single-chain fold screening not complete')
selected=json.loads(source.read_text())
if len(selected)<=1:raise SystemExit(0)
picked=list(reversed(selected[1:]))
seqs={x['id']:x['sequence'] for x in picked}
(a/'inputs/sequences.json').write_text(json.dumps(seqs,indent=2))
w=d.parents[2]/'runs/TL1A/esmfold2-calibration-20261120'
py='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',ESM_SEED='46',OMP_NUM_THREADS='4',PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',PYTHONPATH=str(w/'biohub-esm'))
subprocess.run([py,'-u',str(a/'predict.py'),str(w/'weights-xet'),*seqs],env=env,cwd=a,check=True)

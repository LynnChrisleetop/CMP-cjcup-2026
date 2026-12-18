from pathlib import Path
import os,sys,subprocess,json
a=Path(__file__).resolve().parent
d=a.parent
sid='tl_independent_alternate_helices_design_0_1'
w=d.parents[2]/'runs/TL1A/esmfold2-calibration-20261120'
env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',OMP_NUM_THREADS='4',ESM_SEED='46',ESM_STATUS_FILE='status-46.json')
esm='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
subprocess.run([esm,'-u',str(a/'predict.py'),str(w/'weights-xet'),sid],cwd=a,env=env,check=True)
p=a/'seed46'/sid
dest=d/'ESM'/'seed46'/sid
assert json.loads((p/'result.json').read_text())['id']==sid
if not dest.exists():p.rename(dest)

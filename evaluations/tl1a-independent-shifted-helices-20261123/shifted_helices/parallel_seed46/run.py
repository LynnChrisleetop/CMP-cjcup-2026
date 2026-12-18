from pathlib import Path
import subprocess,os
a=Path(__file__).resolve().parent
w=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120')
sid='tl_independent_shifted_helices_design_0_1'
subprocess.run(['/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python',str(a/'predict.py'),str(w/'weights-xet'),sid],env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',ESM_SEED='46',OMP_NUM_THREADS='4',PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True',PYTHONPATH=str(w/'biohub-esm')),check=True)
dst=a.parent/'ESM/seed46'/sid
if not dst.exists():(a/'seed46'/sid).rename(dst)

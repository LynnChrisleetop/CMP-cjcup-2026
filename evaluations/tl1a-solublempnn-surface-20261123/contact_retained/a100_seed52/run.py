from pathlib import Path
import subprocess,os
a=Path(__file__).resolve().parent
w=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/runs/TL1A/esmfold2-calibration-20261120')
sid='tl_solmpnn_a11e_a14r'
subprocess.run(['/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python',str(a/'predict.py'),str(w/'weights-xet'),sid,'tl_i79t_contact_53A'],env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',ESM_SEED='52',OMP_NUM_THREADS='4',PYTHONPATH=str(w/'biohub-esm')),check=True)
dst=a.parent/'ESM/seed52'/sid
dst.parent.mkdir(exist_ok=True)
if not dst.exists():(a/'seed52'/sid).rename(dst)

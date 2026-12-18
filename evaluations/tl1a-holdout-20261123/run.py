from pathlib import Path
import sys,os,subprocess
root=Path(__file__).resolve().parent
d=root/sys.argv[1]
w=root.parents[1]/'runs/TL1A/esmfold2-calibration-20261120'
env=dict(os.environ,CUDA_VISIBLE_DEVICES=sys.argv[2],ESM_SEED=sys.argv[3],OMP_NUM_THREADS='4',PYTHONPATH=str(w/'biohub-esm'),PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True')
subprocess.run(['/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python','-u',str(d/'predict.py'),str(w/'weights-xet'),*sys.argv[4:]],env=env,check=True)

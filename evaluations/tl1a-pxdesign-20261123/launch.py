import os,subprocess,time
from pathlib import Path
w=Path(__file__).resolve().parent
for _ in range(240):
 if (w/'INSTALL_OK').exists():break
 time.sleep(15)
else:raise TimeoutError('PXDesign environment not ready')
runner=w/'venv/bin/pxdesign'
args=[str(runner),'infer','-i',str(w/'stable-face.yaml'),'-o',str(w/'designs'),'--N_sample','4','--dtype','bf16','--use_fast_ln','False']
print(args,flush=True)
subprocess.run(args,cwd=w/'source',env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4'),check=True)
(w/'GENERATION_OK').touch()

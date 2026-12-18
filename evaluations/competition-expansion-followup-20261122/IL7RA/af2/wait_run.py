from pathlib import Path
import sys,os,time,subprocess
r=Path(__file__).resolve().parent
for _ in range(120):
 if (r.parent/'confirmation-complete.json').exists():break
 time.sleep(5)
else:raise TimeoutError('IL7RA GPU wait')
subprocess.run([sys.executable,str(r/'run_standard.py'),'il7_long_design_7_1'],env=dict(os.environ,CUDA_VISIBLE_DEVICES='1',AF_MODELS='1,3'),check=True)

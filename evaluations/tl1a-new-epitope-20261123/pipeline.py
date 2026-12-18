from pathlib import Path
import subprocess,sys,os
r=Path(__file__).resolve().parent
d=r/sys.argv[1]
esm='/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python'
env=dict(os.environ,OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',BOLTZGEN_PYTHON='/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12')
for label,cmd in [('generation',[sys.executable,'-u',str(d/'run_pilot.py')]),('screen',[esm,'-P','-u',str(r/'screen.py'),d.name]),('finalize',[sys.executable,'-u',str(r/'finalize.py')])]:
 with (d/(label+'.log')).open('w') as out:
  subprocess.run(cmd,cwd=d,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)

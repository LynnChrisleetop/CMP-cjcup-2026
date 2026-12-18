import datetime,os,subprocess,time
from pathlib import Path
w=Path(__file__).resolve().parent
b=w.parents[1].parents[2]
cache=w/'source/release_data'
required=[cache/'ccd_cache'/x for x in ('components.v20240608.cif','components.v20240608.cif.rdkit_mol.pkl','clusters-by-entity-40.txt')]+[cache/'checkpoint/pxdesign_v0.1.0.pt']
old=b/'opt/boltzgen-v6-env/lib/python3.12/site-packages'
for _ in range(240):
 env_ok=(w/'INSTALL_OK').exists() or (w/'OVERLAY_OK').exists()
 if env_ok and all(f.is_file() and f.stat().st_size for f in required):break
 time.sleep(15)
else:raise TimeoutError('PXDesign environment or required weights incomplete')
env=dict(os.environ,CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4',PXDESIGN_GENERATION_ONLY='1')
if (w/'INSTALL_OK').exists():
 cmd=[str(w/'venv/bin/pxdesign')]
else:
 env['PYTHONPATH']=os.pathsep.join(map(str,[w/'source',w/'overlay',old]))
 cmd=['/root/.local/share/uv/python/cpython-3.12.11-linux-x86_64-gnu/bin/python3.12','-c','from pxdesign.runner.cli import cli;cli()']
cmd+=['infer','-i',str(w/'pilot.json'),'-o',str(w/'designs'),'--N_sample','2','--dtype','bf16','--use_fast_ln','False','--use_msa','False']
print(datetime.datetime.now(datetime.timezone.utc).isoformat(),cmd,flush=True)
subprocess.run(cmd,cwd=w/'source',env=env,check=True)
(w/'GENERATION_OK').touch()

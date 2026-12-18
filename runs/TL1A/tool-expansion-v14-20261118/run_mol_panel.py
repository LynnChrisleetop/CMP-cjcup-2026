from pathlib import Path
import json,subprocess,os,time,traceback
r=Path(__file__).resolve().parent;q=Path('/pyg-vepfs/public/qlw/Nuclease-bench/mol1_20261118')
panel=json.loads((r/'panel.json').read_text())
env=os.environ.copy()
env.update(CUDA_VISIBLE_DEVICES='0',MOL_ROOT_DIR=str(q/'release_data'),XDG_CACHE_HOME=str(r/'mol-cache'),TORCH_EXTENSIONS_DIR=str(r/'mol-cache/torch'),TRITON_CACHE_DIR=str(r/'mol-cache/triton'),CUDA_CACHE_PATH=str(r/'mol-cache/cuda'),TMPDIR='/pyg-vepfs/public/qlw/tmp/cjcup-v14',OMP_NUM_THREADS='8',MKL_NUM_THREADS='8')
Path(env['TMPDIR']).mkdir(exist_ok=True)
for sid in panel['binders']:
 out=r/'mol1'/sid
 if (out/'COMPLETE').exists():continue
 for k in range(180):
  free=int(subprocess.check_output(['nvidia-smi','-i','0','--query-gpu=memory.free','--format=csv,noheader,nounits'],text=True).strip())
  if free>=18000:break
  (r/'mol-status.json').write_text(json.dumps({'stage':'waiting_for_memory','free_MiB':free,'id':sid}));time.sleep(10)
 else:raise RuntimeError('GPU memory admission timeout; use A100')
 (r/'mol-status.json').write_text(json.dumps({'stage':'running','id':sid}))
 cmd=[str(q/'env_setup/.venv/bin/python'),str(q/'Mol-1/scripts/runtime/predict.py'),'-i',str(r/'inputs'/(sid+'.mol.json')),'-o',str(out),'--seed','42','--samples','1','--cycles','20','--steps','200','--allow-single-sequence']
 out.parent.mkdir(exist_ok=True)
 with (r/'mol1'/(sid+'.launcher.log')).open('w') as log:
  x=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=3600)
 if x.returncode:
  (r/'mol-status.json').write_text(json.dumps({'stage':'failed','id':sid,'returncode':x.returncode}));raise RuntimeError(sid)
(r/'mol-status.json').write_text(json.dumps({'stage':'complete','cases':3}))

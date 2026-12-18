from pathlib import Path
import sys,os,json,subprocess,time,traceback
r=Path(__file__).resolve().parent;b=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116');t=b/'opt/cjcup-toolkit-v14'
gpu,seed=sys.argv[1:];out=r/('remodel2-seed'+seed);out.mkdir(exist_ok=True)
env={**os.environ,'CUDA_VISIBLE_DEVICES':gpu,'OMP_NUM_THREADS':'4','MKL_NUM_THREADS':'4','FOUNDRY_CHECKPOINT_DIR':str(t/'checkpoints'),'HYDRA_FULL_ERROR':'1'}
cmd=[str(t/'modern-reuse-env/bin/rfd3'),'design','inputs='+str(r/'inputs/rfd3-inputs-v2.json'),'out_dir='+str(out),'ckpt_path='+str(t/'checkpoints/rfd3_full.ckpt'),'seed='+seed,'diffusion_batch_size=1','n_batches=1','compile_model=false','compile_cuda_graphs=false','inference_num_workers=0']
(out/'command.json').write_text(json.dumps(cmd,indent=2));start=time.time();(out/'status.json').write_text(json.dumps({'stage':'running','gpu':gpu,'seed':int(seed)}))
try:
 with (out/'run.log').open('w') as f:subprocess.run(cmd,cwd=r/'inputs',env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=3600)
 files=list(out.glob('*.cif.gz'));assert len(files)==6,len(files)
 (out/'status.json').write_text(json.dumps({'stage':'complete','backbones':len(files),'seconds':time.time()-start}))
except BaseException as e:
 (out/'status.json').write_text(json.dumps({'stage':'failed','error':str(e),'traceback':traceback.format_exc()}));raise


from pathlib import Path
import subprocess,os,json
root=Path('/trisol/output/checkpoint-0001')
env=os.environ.copy()
env.update(OMP_NUM_THREADS='8',MKL_NUM_THREADS='8',FOUNDRY_CHECKPOINT_DIR='/trisol/output/checkpoints',HYDRA_FULL_ERROR='1')
argv=['/trisol/output/modern-env/bin/rfd3','design','inputs='+str(root/'panel/inputs/rfd3-inputs.json'),'out_dir='+str(root/'rfd3-design'),'ckpt_path=/trisol/output/checkpoints/rfd3_full.ckpt','seed=42','diffusion_batch_size=1','n_batches=1','compile_model=false','compile_cuda_graphs=false','inference_num_workers=0']
(root/'rfd3-command.json').write_text(json.dumps(argv,indent=2))
subprocess.run(argv,cwd=root/'panel/inputs',env=env,check=True,timeout=2400)

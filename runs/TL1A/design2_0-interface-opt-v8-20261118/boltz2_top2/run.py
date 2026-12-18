from pathlib import Path
import os,subprocess,json,datetime,traceback
from omegaconf import OmegaConf
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
package=base/'opt/boltzgen-v6-env/lib/python3.12/site-packages/boltzgen'
def state(s,**kw):(r/'status.json').write_text(json.dumps({'stage':s,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2))
try:
 cfg=OmegaConf.load(package/'resources/config/fold.yaml')
 cfg.output=str(r/'outputs');cfg.checkpoint=str(base/'personal/DPcompetition/changjiang-cup-2026/runs/TL1A/boltzgen-v6-pilot-20261118/checkpoints/boltz2_conf_final.ckpt')
 cfg.data.design_dir=str(r/'inputs');cfg.data.target_templates=True;cfg.data.cfg.num_workers=1
 cfg.data.cfg.moldir=str(next((base/'cache/boltzgen-v6/models/datasets--boltzgen--inference-data/snapshots').glob('*/mols.zip')))
 cfg.diffusion_samples=2;cfg.override.use_kernels=False;cfg.trainer.devices=1
 OmegaConf.save(cfg,r/'fold.yaml')
 state('running',samples=2,target_template=True,binder_template=False,MSA='query only')
 subprocess.run([str(base/'opt/boltzgen-v6-env/bin/python'),str(package/'resources/main.py'),str(r/'fold.yaml')],check=True,cwd=r)
 state('complete',samples=2,qualified_candidates=0)
except BaseException as e:state('failed',error=str(e),traceback=traceback.format_exc());raise

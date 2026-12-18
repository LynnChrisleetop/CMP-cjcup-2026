from pathlib import Path
import subprocess,os,json,time,datetime,traceback,hashlib
r=Path(__file__).resolve().parent
base=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116')
prefix=base/'opt/boltzgen-v6-env'
env=os.environ.copy()
env.update(CUDA_VISIBLE_DEVICES='0',HF_HOME=str(base/'cache/boltzgen-v6/huggingface'),UV_CACHE_DIR=str(base/'cache/boltzgen-v6/uv'),TMPDIR='/pyg-vepfs/public/qlw/tmp/boltzgen-v6-20261118',PYTHONUNBUFFERED='1')
env['HF_HUB_DISABLE_XET']='1'
def state(stage,**kw):
 p=r/'status.json.tmp';p.write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2));p.replace(r/'status.json')
def run(args):
 print('COMMAND',args,flush=True)
 subprocess.run(args,cwd=r,env=env,check=True)
try:
 state('waiting_environment',worker_pid=os.getpid())
 start=time.monotonic()
 while True:
  s=json.loads((r/'install-status.json').read_text())
  if s['stage']=='complete':break
  if s['stage']=='failed':raise RuntimeError('Environment installation failed; see install-status.json')
  if time.monotonic()-start>7200:raise TimeoutError('Environment installation exceeded two hours')
  time.sleep(15)
 state('waiting_previous_arm',worker_pid=os.getpid())
 while json.loads((r.parent/'fourhelix96/status.json').read_text())['stage'] not in ['complete','failed']:time.sleep(10)
 state('checking_input',worker_pid=os.getpid())
 run([str(prefix/'bin/boltzgen'),'check',str(r/'design.yaml'),'--output',str(r/'checked'),'--cache',str(base/'cache/boltzgen-v6/models')])
 run([str(prefix/'bin/python'),str(r/'verify_input.py')])
 state('generating',worker_pid=os.getpid(),num_designs=4,steps=['design','inverse_folding'])
 run([str(prefix/'bin/boltzgen'),'run',str(r/'design.yaml'),'--output',str(r/'outputs'),'--protocol','protein-anything','--num_designs','4','--diffusion_batch_size','1','--devices','1','--use_kernels','false','--num_workers','1','--cache',str(base/'cache/boltzgen-v6/models'),'--design_checkpoints',str(r/'checkpoints/boltzgen1_diverse.ckpt'),'--inverse_fold_checkpoint',str(r/'checkpoints/boltzgen1_ifold.ckpt'),'--folding_checkpoint',str(r/'checkpoints/boltz2_conf_final.ckpt'),'--inverse_fold_avoid','C','--inverse_fold_num_sequences','2','--config','design','data.cfg.disulfide_prob=0.0','data.cfg.disulfide_on=false','--steps','design','inverse_folding'])
 files=[p for p in (r/'outputs').rglob('*') if p.is_file()]
 (r/'outputs-SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(r))+'\n' for p in files))
 state('complete',generation_only=True,worker_pid=os.getpid(),files=len(files),qualified_candidates=None,note='Generation and inverse folding only; independent validation required.')
except BaseException as e:
 state('failed',worker_pid=os.getpid(),error=str(e),traceback=traceback.format_exc());raise

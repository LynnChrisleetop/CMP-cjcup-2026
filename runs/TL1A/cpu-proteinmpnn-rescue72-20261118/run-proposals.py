
from pathlib import Path
import json,subprocess,os,time
r=Path(__file__).resolve().parent
env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',PYTHONDONTWRITEBYTECODE='1',TMPDIR=str(r/'tmp'))
(r/'tmp').mkdir(exist_ok=True)
results=[]
for row in json.loads((r/'backbone-selection.json').read_text()):
 if not row['selected']:continue
 for temp in [.1,.2]:
  out=r/(row['label']+'_T'+str(temp));out.mkdir(exist_ok=True)
  args=['/pyg-vepfs/public/qlw/LigandMPNN/.pixi/envs/default/bin/python','/pyg-vepfs/public/qlw/LigandMPNN/run.py','--model_type','protein_mpnn','--checkpoint_protein_mpnn','/pyg-vepfs/public/qlw/LigandMPNN/model_params/proteinmpnn_v_48_020.pt','--pdb_path',row['input'],'--out_folder',str(out),'--chains_to_design','D','--omit_AA','C','--batch_size','1','--number_of_batches','4','--temperature',str(temp),'--seed',str(987751+int(temp*10)),'--save_stats','1']
  (out/'command.json').write_text(json.dumps(args,indent=2))
  start=time.monotonic()
  with (out/'run.log').open('w') as f:x=subprocess.run(args,cwd='/pyg-vepfs/public/qlw/LigandMPNN',env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
  results.append({'label':row['label'],'temperature':temp,'exit_code':x.returncode,'elapsed_seconds':time.monotonic()-start})
  (r/'status.json').write_text(json.dumps(results,indent=2))
  if x.returncode:raise SystemExit(x.returncode)
(r/'COMPLETE').write_text('Sequence proposals only; require independent fold/interface validation.')

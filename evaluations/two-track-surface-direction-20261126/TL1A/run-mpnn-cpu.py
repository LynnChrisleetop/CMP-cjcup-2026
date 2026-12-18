import json,os,subprocess
from pathlib import Path
w=Path(__file__).resolve().parent
tool=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14')
audit=json.loads((w/'position-audit.json').read_text())
positions=(47,64)
out=w/'mpnn-cpu';out.mkdir(exist_ok=True)
for row in audit['models']:
 seed=row['seed'];folder=out/f'seed{seed}';folder.mkdir(exist_ok=True)
 pdb=Path(row['source']); fixed=folder/'fixed.jsonl'
 fixed.write_text(json.dumps({pdb.stem:{**{c:[] for c in 'ABC'},'D':[i for i in range(1,73) if i not in positions]}})+'\n')
 args=[str(tool/'modern-reuse-env/bin/python'),'-Bu',str(tool/'ProteinMPNN/protein_mpnn_run.py'),
      '--pdb_path',str(pdb),'--pdb_path_chains','D','--fixed_positions_jsonl',str(fixed),'--out_folder',str(folder),
      '--use_soluble_model','--model_name','v_48_020','--conditional_probs_only','1','--num_seq_per_target','4','--batch_size','1','--seed',str(7520+seed)]
 with (folder/'command.json').open('w') as h:json.dump(args,h,indent=2)
 with (folder/'mpnn.log').open('w') as h:
  subprocess.run(args,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='3',OPENBLAS_NUM_THREADS='2'),stdout=h,stderr=subprocess.STDOUT,check=True)

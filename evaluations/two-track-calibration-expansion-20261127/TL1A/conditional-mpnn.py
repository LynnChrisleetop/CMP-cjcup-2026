from concurrent.futures import ThreadPoolExecutor
import json,os,subprocess
from pathlib import Path
work=Path(__file__).resolve().parent
project=work.parents[2]
root=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14')
audit=json.loads((work/'ensemble-site-audit.json').read_text())
def evaluate(request):
 family,idx=request
 row=audit[family]
 folder=work/'conditional'/f'{family}-{idx}'
 folder.mkdir(parents=True,exist_ok=True)
 source=project/row['models'][idx]['source']
 names=[x['position'] for x in row['cpu_top'][:5] if x['min_sasa_A2']>=9.]
 fixed=folder/'fixed.jsonl'
 fixed.write_text(json.dumps({source.stem:{**{c:[] for c in 'ABC'},'D':[i for i in range(1,len(row['original'])+1) if i not in names]}})+'\n')
 args=[str(root/'modern-reuse-env/bin/python'),'-Bu',str(root/'ProteinMPNN/protein_mpnn_run.py'),
       '--pdb_path',str(source),'--pdb_path_chains','D','--fixed_positions_jsonl',str(fixed),'--out_folder',str(folder),
       '--use_soluble_model','--model_name','v_48_020','--conditional_probs_only','1','--num_seq_per_target','2',
       '--batch_size','1','--seed',str(112210+idx)]
 with (folder/'command.json').open('w') as h:json.dump(args,h,indent=2)
 with (folder/'mpnn.log').open('w') as h:
  subprocess.run(args,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1'),
                 stdout=h,stderr=subprocess.STDOUT,check=True)
 print(family,idx,flush=True)
with ThreadPoolExecutor(max_workers=3) as pool:
 list(pool.map(evaluate,[(k,i) for k in audit for i in range(2)]))

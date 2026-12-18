from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,os,subprocess

w=Path(__file__).resolve().parent
project=w.parents[2]
tool=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14')
audit=json.loads((w/'interface-audit.json').read_text())
def process(seed):
    row=audit[str(seed)]
    src=project/row['source']/'model.pdb'
    out=w/'mpnn'/str(seed)
    out.mkdir(parents=True,exist_ok=True)
    fixed=out/'fixed.jsonl'
    fixed.write_text(json.dumps({src.stem:{**{c:[] for c in 'ABC'},'D':[n for n in range(1,73) if n not in (53,54,55,56)]}})+'\n')
    cmd=[str(tool/'modern-reuse-env/bin/python'),'-Bu',str(tool/'ProteinMPNN/protein_mpnn_run.py'),
        '--pdb_path',str(src),'--pdb_path_chains','D','--fixed_positions_jsonl',str(fixed),'--out_folder',str(out),
        '--use_soluble_model','--model_name','v_48_020','--conditional_probs_only','1','--num_seq_per_target','2','--batch_size','1','--seed',str(123550+seed)]
    (out/'command.json').write_text(json.dumps(cmd,indent=2)+'\n')
    with (out/'mpnn.log').open('w') as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,
            env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1'))
    print(seed,flush=True)
with ThreadPoolExecutor(max_workers=3) as p:
 list(p.map(process,(84,112,119)))

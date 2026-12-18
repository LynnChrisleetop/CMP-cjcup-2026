from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,os,subprocess
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist

work=Path(__file__).resolve().parent
base=work.parent/'complex/inference'
tool=Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14')
key='tl_stability_tail72_k54q'
alphabet='ACDEFGHIKLMNPQRSTVWYX'
def process(seed):
    source=base/f'seed{seed}'/key/'model.pdb'
    model=PDBParser(QUIET=True).get_structure('x',source)[0]
    bind=[a for a in model['D'].get_atoms() if a.element not in ('H','D')]
    tar=[a for k in 'ABC' for a in model[k].get_atoms() if a.element not in ('H','D')]
    report={}
    for name,limit in [('native',set()),('terminal_atom_deletion_proxy',{'NE','CZ','NH1','NH2'})]:
        a=[x for x in bind if x.parent.id[1]!=30 or x.name not in limit]
        d=cdist([x.coord for x in a],[x.coord for x in tar])
        r={(a[i].parent.id[1],tar[j].parent.parent.id,tar[j].parent.id[1]) for i,j in zip(*(d<4.5).nonzero())}
        report[name]=dict(contacts=len(r),R30_contacts=sorted((c,t) for i,c,t in r if i==30),
             narrowest_A=float(d.min()),hard_overlap=int((d<1.5).sum()))
    folder=work/'conditional'/str(seed)
    folder.mkdir(parents=True,exist_ok=True)
    fixed=folder/'fixed.jsonl'
    fixed.write_text(json.dumps({source.stem:{**{c:[] for c in 'ABC'},'D':[i for i in range(1,73) if i!=30]}})+'\n')
    cmd=[str(tool/'modern-reuse-env/bin/python'),'-Bu',str(tool/'ProteinMPNN/protein_mpnn_run.py'),
       '--pdb_path',str(source),'--pdb_path_chains','D','--fixed_positions_jsonl',str(fixed),'--out_folder',str(folder),
       '--use_soluble_model','--model_name','v_48_020','--conditional_probs_only','1','--num_seq_per_target','2',
       '--batch_size','1','--seed',str(129300+seed)]
    with (folder/'mpnn.log').open('w') as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1'))
    z=np.load(next((folder/'conditional_probs_only').glob('*.npz')))
    assert alphabet[z['S'][29]]=='R'
    p=np.exp(z['log_p'][:,29]).mean(0)
    return seed,dict(source=str(source),proxies=report,conditional_probabilities={aa:float(p[i]) for i,aa in enumerate(alphabet)})
with ThreadPoolExecutor(max_workers=2) as pool:
 r=dict(pool.map(process,(123,124)))
(work/'audit.json').write_text(json.dumps(r,indent=2)+'\n')
for k,p in r.items():
  print(k,p['proxies'], sorted(p['conditional_probabilities'].items(),key=lambda x:-x[1])[:10],flush=True)

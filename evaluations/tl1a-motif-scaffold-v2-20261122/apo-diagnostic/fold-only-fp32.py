from pathlib import Path
import json,random,sys
import numpy as np
import torch
from Bio.PDB import MMCIFParser
from esm.models.esmfold2 import ESMFold2InputBuilder,EsmFold2Model,ProteinInput,StructurePredictionInput
root=Path(__file__).resolve().parent
out=root/'fold-only'
out.mkdir(exist_ok=True)
rows=json.loads((root/'selected.json').read_text())
weights=Path(sys.argv[1])
builder=ESMFold2InputBuilder(ccd_cache=weights)
model=EsmFold2Model.from_pretrained(weights,device='cpu',esmc_precision='fp32').eval()
model.set_chunk_size(32)
print('model loaded',flush=True)
parser=MMCIFParser(QUIET=True)
def coords(path,chain):
 return np.array([res['CA'].coord for res in parser.get_structure('x',path)[0][chain]])
def rmsd(x,y):
 x=x-x.mean(0);y=y-y.mean(0)
 u,_,v=np.linalg.svd(x.T@y)
 return float(np.sqrt(np.mean(np.sum((x@u@np.diag([1,1,np.linalg.det(u@v)])@v-y)**2,axis=1))))
results={}
for row in rows:
 sid=row['id']
 print('fold',sid,flush=True)
 random.seed(46);np.random.seed(46);torch.manual_seed(46)
 spec=StructurePredictionInput(sequences=[ProteinInput(id='A',sequence=row['sequence'])])
 pred=builder.fold(model,spec,num_loops=20,num_sampling_steps=200,num_diffusion_samples=1,seed=46,msa_max_depth=1024,complex_id=sid)
 structure=out/(sid+'.cif')
 structure.write_text(pred.complex.to_mmcif())
 quality=pred.plddt.float().numpy().squeeze()
 plddt=float(quality.mean()*(100 if quality.max()<=1.01 else 1))
 deviation=rmsd(coords(structure,'A'),coords(row['source'],'D'))
 results[sid]=dict(plddt=plddt,design_CA_RMSD_A=deviation,passed=plddt>=70 and deviation<=4,device='CPU',esmc_precision='fp32')
 print(sid,results[sid],flush=True)
 tmp=out/'results.tmp'
 tmp.write_text(json.dumps(results,indent=2));tmp.replace(out/'results.json')

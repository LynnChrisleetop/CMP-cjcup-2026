import sys
from pathlib import Path
sys.path.insert(0,'/pyg-vepfs/public/qlw/bohrium-competitions-20261116/personal/DPcompetition/changjiang-cup-2026/evaluations/two-track-surface-direction-20261126')
import common as c
c.plan["screen_seed"]=103
c.plan["primary_profile"]['TL1A']='history'
import sys
from pathlib import Path
import numpy as np
from esm.models.esmfold2 import ESMFold2InputBuilder, EsmFold2Model, ProteinInput, StructurePredictionInput
import common as c

work=Path(sys.argv[1])
track=sys.argv[2]
rows=c.read(work/'panel.json')
profile=c.profiles['profiles'][c.plan['primary_profile'][track]]
sigma=c.profiles['sampler']['max_inference_sigma']
out=work/'monomer'
out.mkdir(exist_ok=True)
path=out/'results.json'
data=c.read(path) if path.is_file() else {}
needed=[x for x in rows if x['id'] not in data]
if not needed:
    sys.exit(0)
builder=ESMFold2InputBuilder(ccd_cache=c.weights)
model=EsmFold2Model.from_pretrained(c.weights,device='cuda',esmc_precision='bf16').eval()
model.set_chunk_size(32)
for row in needed:
    cid=row['id']
    source=c.load_model(Path(row['source']))[row.get('binder_chain','D')]
    sequence=row['sequence']
    assert len(source)==len(sequence) and set(sequence)<=set('ACDEFGHIKLMNPQRSTVWY')
    input_data=StructurePredictionInput(sequences=[ProteinInput(id='A',sequence=sequence)])
    result=builder.fold(model,input_data,num_loops=profile['loops'],num_sampling_steps=profile['schedule_entries'],
        max_inference_sigma=sigma,num_diffusion_samples=1,seed=c.plan['screen_seed'],complex_id=cid)
    path_model=out/f'{cid}.cif'
    path_model.write_text(result.complex.to_mmcif())
    chain=c.load_model(path_model)['A']
    assert c.seq(chain)==sequence
    rms=c.geometry.fit(c.geometry.ca(chain),c.geometry.ca(source))[-1]
    quality=result.plddt.float().numpy()
    plddt=float(quality.mean()*(100 if quality.max()<=1.01 else 1))
    data[cid]=dict(plddt=plddt,design_CA_RMSD_A=rms,passed=plddt>=70 and rms<=4,
                       prediction_path=str(path_model),schedule_profile=c.plan['primary_profile'][track])
    c.dump(path,data)

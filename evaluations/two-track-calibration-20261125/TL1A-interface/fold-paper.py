from pathlib import Path
import json
import random
import sys

from Bio.PDB import MMCIFParser, PDBParser
import numpy as np
import torch
from esm.models.esmfold2 import ESMFold2InputBuilder, EsmFold2Model, ProteinInput, StructurePredictionInput


root = Path(__file__).resolve().parent
out = root / ('fold-'+json.loads((root/'worker-config.json').read_text())['profile'])
out.mkdir(exist_ok=True)
rows = json.loads((root/'selected.json').read_text())
cfg = json.loads((root/'worker-config.json').read_text())
bridge = json.loads((root/'profiles.json').read_text())
profile = bridge['profiles'][cfg['profile']]
steps = profile['schedule_entries']
sigma_cap = bridge['sampler']['max_inference_sigma']
seed = cfg['initial_seed']
weights = Path(sys.argv[1])
pdb = PDBParser(QUIET=True)
cif = MMCIFParser(QUIET=True)
result_file = out/'results.json'
results = json.loads(result_file.read_text()) if result_file.exists() else {}


def coordinates(path, chain):
    parser = pdb if path.suffix.lower() == '.pdb' else cif
    return np.array([r['CA'].coord for r in parser.get_structure('x',path)[0][chain]])


def rmsd(x,y):
    assert x.shape == y.shape
    px, py = x-x.mean(0), y-y.mean(0)
    u, _, v = np.linalg.svd(px.T@py)
    rot = u @ np.diag([1,1,np.linalg.det(u@v)]) @ v
    return float(np.sqrt(np.mean(np.sum((px@rot-py)**2,axis=1))))


for row in rows:
    if row['id'] in results:
        held = results[row['id']]
        assert held['seed']==seed and held['protocol']==cfg['profile'] and held['executed_sampling_steps']==profile['executed_steps']
        assert held['sequence_sha256']==row['sequence_sha256']
        assert (out/(row['id']+'.cif')).is_file()
pending=[row for row in rows if row['id'] not in results]
if not pending:
    sys.exit(0)

builder = ESMFold2InputBuilder(ccd_cache=weights)
assert torch.cuda.get_device_name() == bridge['device']
model = EsmFold2Model.from_pretrained(weights,device='cuda',esmc_precision='bf16').eval()
model.set_chunk_size(bridge['chunk_size'])
noise = model.structure_head.inference_noise_schedule
trace = {}


def traced(entries=None,device=None):
    values = noise(entries,device)
    if entries==steps:
        kept = values[values <= sigma_cap]
        trace.update(schedule_entries=entries,executed_sampling_steps=len(kept),sigma_cap=sigma_cap,
                     kept_first_sigma=float(kept[0]))
        assert len(kept)==profile['executed_steps']
    return values


model.structure_head.inference_noise_schedule=traced
for row in pending:
    sid=row['id']
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.reset_peak_memory_stats()
    trace.clear()
    spec=StructurePredictionInput(sequences=[ProteinInput(id='A',sequence=row['sequence'])])
    pred=builder.fold(model,spec,num_loops=profile['loops'],num_sampling_steps=steps,
                      num_diffusion_samples=1,seed=seed,max_inference_sigma=sigma_cap,complex_id=sid)
    assert trace['executed_sampling_steps']==profile['executed_steps']
    structure=out/(sid+'.cif')
    structure.write_text(pred.complex.to_mmcif())
    quality=pred.plddt.float().numpy().squeeze()
    plddt=float(quality.mean()*(100 if quality.max()<=1.01 else 1))
    deviation=rmsd(coordinates(structure,'A'),coordinates(Path(row['source']),row['binder_chain']))
    passed=plddt>=cfg['minimum_monomer_plddt'] and deviation<=cfg['maximum_monomer_ca_rmsd_A']
    results[sid]=dict(seed=seed,protocol=cfg['profile'],loops=profile['loops'],
                      sequence_sha256=row['sequence_sha256'],plddt=plddt,design_CA_RMSD_A=deviation,
                      passed=passed,device=torch.cuda.get_device_name(),prediction_path=str(structure),
                      peak_gpu_GiB=torch.cuda.max_memory_allocated()/2**30,**trace)
    tmp=result_file.with_suffix('.tmp')
    tmp.write_text(json.dumps(results,indent=2)+'\n')
    tmp.replace(result_file)
    print(sid,results[sid],flush=True)

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import jax
import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from colabdesign import mk_afdesign_model
import functions as bc
from functions import colabdesign_utils as bcd

ROOT = Path(__file__).resolve().parent
OPT = Path('/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/BindCraft')
PARSER = PDBParser(QUIET=True)

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def save(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')

parser = argparse.ArgumentParser()
parser.add_argument('plan', type=Path)
parser.add_argument('--preflight', action='store_true')
args = parser.parse_args()
plan = json.loads(args.plan.read_text())
work = args.plan.resolve().parent
structure = Path(plan['target']).resolve()
target_chain = plan['chain']
target = PARSER.get_structure('t', structure)[0][target_chain]
seed_list = plan['seeds']
length = plan['length']
hotspots = plan['hotspots']
requested = {x.strip(target_chain) for x in hotspots.split(',')}
assert all(int(x) in target and 'CA' in target[int(x)] for x in requested)
assert len(set(seed_list)) == len(seed_list)
cfg = json.loads((OPT/'settings_advanced/default_4stage_multimer.json').read_text())
cfg.update(af_params_dir=str(OPT), dssp_path=str(OPT/'functions/dssp'),
           dalphaball_path=str(OPT/'functions/DAlphaBall.gcc'), design_algorithm='3stage',
           soft_iterations=12, temporary_iterations=10, hard_iterations=4,
           num_recycles_design=1, use_i_ptm_loss=False, sample_models=False, enable_mpnn=False,
           save_design_animations=False, save_design_trajectory_plots=False,
           optimise_beta=False, remove_unrelaxed_trajectory=False)
if args.preflight:
    model=mk_afdesign_model(protocol='binder', debug=False, data_dir=str(OPT),
       use_multimer=True,num_recycles=1,model_names=['model_1_multimer_v3'])
    model.prep_inputs(pdb_filename=str(structure),chain=target_chain,binder_len=length,
                      hotspot=hotspots,seed=seed_list[0],rm_aa=cfg['omit_AAs'])
    observed={str(model._pdb['idx']['residue'][int(k)]) for k in model.opt['hotspot']}
    assert observed==requested,(observed,requested)
    assert [model._target_len,model._binder_len]==[len(target),length]
    save(work/'tool-preflight.json',dict(backend=jax.default_backend(),target_sha256=digest(structure),
         hotspot_positions=sorted(observed),source_sha256=digest(OPT/'functions/colabdesign_utils.py'),
         runner_sha256=digest(__file__),settings=cfg,target_length=len(target),binder_length=length))
    raise SystemExit(0)

assert jax.default_backend()=='gpu'
assert json.loads((work/'tool-preflight.json').read_text())['target_sha256']==digest(structure)
paths=bc.generate_directories(str(work/'trajectory'))
failure_csv=work/'trajectory/failure.csv'
if not failure_csv.exists():
    bc.generate_filter_pass_csv(str(failure_csv),str(OPT/'settings_filters/default_filters.json'))
models,_,_=bc.load_af2_models(True)
summary=work/'completed.json'
records=json.loads(summary.read_text()) if summary.exists() else []
for seed in seed_list:
    tag=f'{plan["id"]}_{seed}'
    if any(r['id']==tag for r in records):
        continue
    start=time.monotonic()
    print('Starting',tag,flush=True)
    model=bcd.binder_hallucination(tag,str(structure),target_chain,hotspots,length,seed,
          cfg['weights_helicity'],models,dict(cfg),paths,str(failure_csv))
    reason=model.aux['log']['terminate']
    base='Trajectory/'+reason if reason else 'Trajectory'
    result=Path(paths[base])/f'{tag}.pdb'
    c=list(PARSER.get_structure(tag,result)[0])
    seq=''.join(seq1(x.resname) for x in c[1])
    assert [len(x) for x in c]==[len(target),length]
    assert seq==model.get_seq(get_best=True)[0]
    aux=model._tmp["best"]["aux"]
    pae=np.asarray(aux["pae"],dtype=np.float32)
    plddt=np.asarray(aux["plddt"],dtype=np.float32)
    total=len(target)+length
    assert pae.shape==(total,total) and plddt.shape==(total,), (pae.shape,plddt.shape,total)
    assert np.isfinite(pae).all() and np.isfinite(plddt).all()
    confidence=result.with_suffix('.npz')
    np.savez_compressed(confidence,pae_angstrom=pae,plddt_fraction=plddt)
    gpu=subprocess.check_output(['nvidia-smi','--query-gpu=name,memory.used','--format=csv,noheader'],text=True).strip()
    row=dict(id=tag,seed=seed,sequence=seq,source=str(result),source_sha256=digest(result),
         confidence=str(confidence),confidence_sha256=digest(confidence),trajectory_seconds=time.monotonic()-start,completion='native_trajectory_complete',
         native_filter_result=reason or 'pass',cuda_end_snapshot=gpu,
         binder_plddt=float(bcd.get_best_plddt(model,length)))
    records.append(row)
    save(summary,records)
    print(json.dumps(row),flush=True)

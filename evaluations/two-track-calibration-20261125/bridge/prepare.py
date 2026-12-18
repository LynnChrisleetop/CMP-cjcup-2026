import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

run = Path(__file__).resolve().parent
evaluations = run.parents[1]
project = evaluations.parent
archives = evaluations / 'two-track-symmetry-review-20261125'
calibration = project / 'runs/TL1A/esmfold2-calibration-20261120'
repository = calibration / 'biohub-esm'
weights = calibration / 'weights-xet'
config = json.loads((weights/'config.json').read_text())
head = config['structure_head']
sigma_data = head['diffusion_module']['sigma_data']
power = head['inference_exponent']
high = head['inference_sigma_max_ratio']
low = head['inference_sigma_min_ratio']
cap = head['inference_sigma_cap']
def count(requested):
    return 1 + sum(sigma_data*(high**(1/power)+(i/(requested-1))*(low**(1/power)-high**(1/power)))**power<=cap
                   for i in range(requested))
assert (sigma_data,power,high,low,cap)==(16.0,7.0,160.0,0.0004,256.0)
assert count(100)==68 and count(200)==134 and count(68)==46
def sha(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def write(path, obj):
    path.write_text(json.dumps(obj,indent=2)+'\n')

commit = subprocess.check_output(['git','-C',str(repository),'rev-parse','HEAD'],text=True).strip()
sources = ('esm/models/esmfold2/processor.py','esm/models/esmfold2/model.py','esm/models/esmfold2/layers.py')
sha_sources = {file:sha(repository/file) for file in sources}
for file,digest in sha_sources.items():
    committed = subprocess.check_output(['git','-C',str(repository),'show',f'{commit}:{file}'])
    assert hashlib.sha256(committed).hexdigest()==digest,file
ids = {
    'TL1A':['tl_prospective_fixed_2','tl1a_surface_followup_1'],
    'IL7RA':['il7_long_design_7_1','il7ra_surface_followup_1'],
}
write(run/'profiles.json',dict(
    publication='https://www.biorxiv.org/content/10.64898/2026.06.03.729735v1.full',
    official_match='unverified',
    comparison_seed=59,screen_seed=61,holdout_seeds=[62,63],
    sample_count=1,templates=False,protein_msa='target only',
    runtime_commit=commit,runtime_source_sha256=sha_sources,
    checkpoint_path=str(weights),checkpoint_config_sha256=sha(weights/'config.json'),
    checkpoint_index_sha256=sha(weights/'model.safetensors.index.json'),
    checkpoint_shards={f.name:f.stat().st_size for f in sorted(weights.glob('model*.safetensors'))},
    sampler=dict(sigma_data=sigma_data,power=power,sigma_max_ratio=high,sigma_min_ratio=low,
                 max_inference_sigma=cap,noise_scale=head['noise_scale'],step_scale=head['step_scale'],
                 gamma_min=head['gamma_min'],gamma_0=head['gamma_0']),
    profiles=dict(history=dict(loops=20,schedule_entries=200,executed_steps=count(200)),
                  paper_schedule=dict(loops=10,schedule_entries=100,executed_steps=count(100))),
    direct_68_argument_executed_steps=count(68),
    bridge_ids=ids,device='NVIDIA A100-SXM4-80GB',chunk_size=32,msa_column_mask_rate=.1,lm_dropout=.3,
    historical_effective_steps_basis='derived from verified pinned source and default cap, no recorded trace in older outputs',
    input_choice='Reuse paired seed 59 on the same OpenFold3 A100.',
))
for target,names in ids.items():
    old=archives/target/'refold'
    dst=run/target
    inputs=dst/'inputs'
    inputs.mkdir(exist_ok=True)
    for name in ('target.fasta','target.a3m','ipsae-pinned.py'):
        f=inputs/name
        source=(old/'inputs'/name).resolve()
        if not f.exists():f.symlink_to(source)
        assert sha(f)==sha(source)
    seqs=json.loads((old/'inputs/sequences.json').read_text())
    write(inputs/'sequences.json',{x:seqs[x] for x in names})
    code=(old/'predict.py').read_text()
    code=code.replace('loops = 20\nsteps = 200', '''profile_name = os.environ.get("ESM_BRIDGE_PROFILE", "paper_schedule")
bridge = json.loads((root.parent/"profiles.json").read_text())
profile = bridge["profiles"][profile_name]
loops = profile["loops"]
steps = profile["schedule_entries"]
cap = bridge["sampler"]["max_inference_sigma"]
trace = {}''')
    code=code.replace('    model.set_chunk_size(32)', '''    model.set_chunk_size(32)
    schedule = model.structure_head.inference_noise_schedule
    def trace_schedule(entries=None, device=None):
        values = schedule(entries, device)
        if entries == steps:
            kept = values[values <= cap]
            trace.update(schedule_entries=entries, executed_steps=len(kept), sigma_cap=cap,
                         untruncated_first_sigma=float(values[0]), kept_first_sigma=float(kept[0]))
            assert trace["executed_steps"] == profile["executed_steps"], trace
        return values
    model.structure_head.inference_noise_schedule = trace_schedule''')
    code=code.replace('        result = builder.fold(', '        trace.clear()\n        result = builder.fold(')
    code=code.replace('num_diffusion_samples=1, seed=seed, msa_max_depth=', 'num_diffusion_samples=1, seed=seed, max_inference_sigma=cap, msa_max_depth=')
    code=code.replace('        cif = dest / "model.cif"', '''        assert trace and trace["executed_steps"] == profile["executed_steps"], trace
        (dest / "schedule-trace.json").write_text(json.dumps(trace, indent=2))
        cif = dest / "model.cif"''')
    code=code.replace('sampling_steps=steps, msa_sha256=digest', 'sampling_steps=steps, executed_sampling_steps=trace["executed_steps"], protocol=profile_name, msa_sha256=digest')
    ast.parse(code)
    (dst/'predict.py').write_text(code)
    for cid in names:
        dest=old/'seed59'/cid
        record=json.loads((dest/'result.json').read_text())
        assert record['loops']==20 and record['sampling_steps']==200 and record['seed']==59
        assert record['gpu']=='NVIDIA A100-SXM4-80GB' and not record['templates'] and record['samples']==1
        assert record['msa_sha256']==sha(inputs/'target.a3m')
        for name in ('model.pdb','confidence-native.npz'):assert (dest/name).is_file()
print(json.dumps(dict(configured=list(ids),history_executed=count(200),paper_schedule_executed=count(100),
    direct_step_argument_68_executes=count(68),verified_commit=commit)))

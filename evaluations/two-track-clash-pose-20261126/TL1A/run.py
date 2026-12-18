from pathlib import Path
import os
import sys

work = Path(__file__).resolve().parent
old = work.parents[1] / 'two-track-surface-direction-20261126'
sys.path.insert(0, str(old))
import common as c

old_work = old / 'TL1A/property-pair'
tail = 'tl_dualmotif69_2_variant1_tail72'
fixed = 'tl_prospective_fixed_2'
matrix = {75: [tail], 78: [fixed, tail], 79: [fixed, tail]}
profile = 'history'
sequences = c.read(old_work / 'inference/inputs/sequences.json')
config = dict(track='TL1A', profile=profile, matrix=matrix, parent_batch=str(old_work),
              target_msa_sha256=c.sha(c.bridge / 'TL1A/inputs/target.a3m'),
              predictor_sha256=c.sha(old_work / 'inference/predict.py'),
              runtime_commit=c.profiles['runtime_commit'],
              checkpoint_config_sha256=c.profiles['checkpoint_config_sha256'])
c.dump(work / 'preregister.json', config)
c.publish_inputs('TL1A', work, {x: sequences[x] for x in (fixed, tail)})
assert c.sha(work / 'inference/predict.py') == config['predictor_sha256']
rows = []
for seed, ids in matrix.items():
    c.dump(work / 'state.json', dict(stage='running', seed=seed, ids=ids, pid=os.getpid()))
    try:
        got = c.run(seed, ids, 'TL1A', work, profile)
        rows.extend(dict(got[x][0], candidate_id=x, config_path=str(work/'preregister.json'),
                         config_sha256=c.sha(work/'preregister.json'), version=config['runtime_commit'],
                         summary_path=str(work/'model-records.json'), exit_status=0) for x in ids)
        c.dump(work/'model-records.json', rows)
    except Exception as exc:
        c.dump(work / 'state.json', dict(stage='failed', seed=seed, ids=ids, error=str(exc), exit_status=1))
        raise
c.dump(work / 'state.json', dict(stage='complete', prediction_count=len(rows), exit_status=0))

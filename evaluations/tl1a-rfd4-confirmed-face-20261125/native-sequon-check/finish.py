import csv
import fcntl
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

work = Path(__file__).resolve().parent
arm = work.parent
evaluations = arm.parent
project = evaluations.parent
registry = project/'registry'
sha = lambda f: hashlib.sha256(f.read_bytes()).hexdigest()

def json_data(path):
    return json.loads(path.read_text())

def read_rows(path, delimiter='\t'):
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        return reader.fieldnames, list(reader)

state = json_data(work/'state.json')
assert state['stage']=='complete' and state['decision']!='await_properties_review', state
protocol = json_data(work/'protocol.json')
candidates = []
_, geometry = read_rows(arm/'screen-registry.tsv')
sequences = {x['id']:x['sequence'] for x in json_data(arm/'rfd4_arm/generated.json')}
for design in geometry:
    source = Path(design['coordinate_path'])
    sequence = sequences[design['screen_id']]
    digest = hashlib.sha256(sequence.encode()).hexdigest()
    assert digest == design['sequence_sha256'] and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{80}',sequence)
    reason = (state['decision'] if design['candidate_id']==protocol['native_candidate']
              else design['stop_reasons'])
    candidates.append(dict(candidate_id=design['candidate_id'],target_id='TL1A',molecule_type='minibinder',
                           sequence=sequence,length_aa=len(sequence),sequence_sha256=digest,
                           first_generated_at=datetime.fromtimestamp(source.stat().st_mtime,timezone.utc).isoformat(),
                           origin_run_id=arm.name,generation_method='RFD4-Proteina native sequence, supported target face',
                           generation_config_sha256=sha(arm/'rfd4-input.yaml'),status='rejected',rejection_reason=reason))
probe = next(x for x in candidates if x['candidate_id']==protocol['native_candidate'])
manifest_hash = sha(project/'targets/target_manifest_2026-11-03.json')
paths = [work/'state.json',work/'protocol.json',work/'run.py',work/'finish.py',
         work/'ESM/fold-only/results.json']
rows = []
paired = work/'paired-evaluations.tsv'
if paired.is_file():
    paths.extend([paired,work/'interface-diagnosis.json'])
    _, scores = read_rows(paired)
    assert len(scores)==state['full_complex']
    for r in scores:
        out = Path(r['path'])
        report = out/'result.json'
        result = json_data(report)
        assert result['seed']==int(r['seed']) and result['samples']==1 and not result['templates']
        assert result['binder_msa']=='query only' and result['msa_sha256']==sha(work/'ESM/inputs/target.a3m')
        assert result['gpu']=='NVIDIA A100-SXM4-80GB'
        paths.extend([report, out/'model.pdb', out/'confidence-native.npz'])
        if r['candidate_id']==probe['candidate_id']:
            rows.append(dict(evaluation_id=f"{arm.name}:native-sequon:{r['seed']}",
                candidate_id=r['candidate_id'],sequence_sha256=probe['sequence_sha256'],
                target_id='TL1A',target_manifest_sha256=manifest_hash,evaluator_name='ESMFold2',
                evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',
                evaluation_config_sha256=sha(work/'ESM/predict.py'),seed=r['seed'],status='ok',
                summary_path=str(report.relative_to(project)),notes=state['decision']))
with (registry/'.candidate-evaluation-write.lock').open('a') as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for table, pk, additions in [('candidates.tsv','candidate_id',candidates),('evaluations.tsv','evaluation_id',rows)]:
        path=registry/table
        fields, current=read_rows(path)
        exact={r[pk] for r in current}
        signatures={(r['target_id'],r['sequence_sha256']):r for r in current}
        new=[]
        for item in additions:
            if item[pk] in exact:
                continue
            if table=='candidates.tsv' and (item['target_id'],item['sequence_sha256']) in signatures:
                raise RuntimeError(f"Hash already registered under an alias for {item['candidate_id']}")
            new.append(item)
        if new:
            tmp=path.with_suffix('.rfd4.tmp')
            with tmp.open('w',newline='') as stream:
                writer=csv.DictWriter(stream,fields,delimiter='\t')
                writer.writeheader()
                writer.writerows(current+new)
            tmp.replace(path)
(work/'SHA256SUMS').write_text(''.join(f'{sha(path)}  {path}\n' for path in paths))
print(json.dumps(dict(stage=state['stage'],decision=state['decision'],registered_candidates=len(candidates),
                      registered_complex_observations=len(rows),submitted=False)))

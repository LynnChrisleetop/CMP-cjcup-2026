import argparse
import csv
import fcntl
import hashlib
import json
import os
import tempfile
from pathlib import Path

batch = Path(__file__).resolve().parent
project = batch.parents[1]
registry = project / 'registry'
parser = argparse.ArgumentParser()
parser.add_argument('--apply', action='store_true')
args = parser.parse_args()

def rows(path):
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        return reader.fieldnames, list(reader)

def verified_file(relative):
    path = (project / relative).resolve()
    path.relative_to(project)
    assert path.is_file(), path
    return path

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write_table(path, fields, contents):
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, prefix='.evaluations-', newline='', delete=False) as stream:
        pending = Path(stream.name)
        try:
            writer = csv.DictWriter(stream, fields, delimiter='\t')
            writer.writeheader()
            writer.writerows(contents)
            stream.flush()
            os.fsync(stream.fileno())
            os.chmod(pending, path.stat().st_mode & 0o777)
            pending.replace(path)
        finally:
            pending.unlink(missing_ok=True)

with (registry / '.candidate-evaluation-write.lock').open('a') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    _, candidates = rows(registry / 'candidates.tsv')
    by_id = {record['candidate_id']: record for record in candidates}
    assert len(by_id) == len(candidates)
    table = registry / 'evaluations.tsv'
    fields, existing = rows(table)
    ids = {record['evaluation_id']: record for record in existing}
    paths = {record['summary_path'] for record in existing}
    assert len(ids) == len(existing)
    additions = []
    inputs = sorted(batch.glob('**/central-evaluation-proposals.json'))
    for source in inputs:
        for proposal in json.loads(source.read_text()):
            candidate = by_id[proposal['candidate_id']]
            summary = verified_file(proposal['summary_path'])
            summary.relative_to(batch)
            config = verified_file(proposal['config_path'])
            if 'summary_sha256' in proposal:
                assert digest(summary) == proposal['summary_sha256']
            for relative, expected in proposal.get('artifacts', {}).items():
                assert digest(verified_file(relative)) == expected
            status = {'completed': 'ok', 'complete': 'ok', 'failed': 'error'}.get(proposal['status'], proposal['status'])
            assert status in ('ok', 'error', 'incomplete')
            if status == 'ok':
                assert proposal.get('artifacts')
            assert hashlib.sha256(candidate['sequence'].encode()).hexdigest() == candidate['sequence_sha256']
            item = {field: str(proposal.get(field, '')) for field in fields}
            item.update(
                status=status,
                sequence_sha256=candidate['sequence_sha256'],
                target_id=candidate['target_id'],
                target_manifest_sha256=proposal.get('target_manifest_sha256', candidate['target_manifest_sha256']),
                evaluation_config_sha256=digest(config),
            )
            evaluation_id = item['evaluation_id']
            assert evaluation_id.startswith(batch.name + ':')
            if evaluation_id in ids:
                assert ids[evaluation_id] == item, evaluation_id
                continue
            assert item['summary_path'] not in paths, item['summary_path']
            ids[evaluation_id] = item
            paths.add(item['summary_path'])
            additions.append(item)
    if args.apply and additions:
        write_table(table, fields, existing + additions)
    print(json.dumps({'mode': 'apply' if args.apply else 'dry-run',
                      'proposal_files': [str(path.relative_to(batch)) for path in inputs],
                      'new_evaluations': [row['evaluation_id'] for row in additions],
                      'candidates_changed': 0}, indent=2))

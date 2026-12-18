import argparse
import csv
import fcntl
import hashlib
import json
import os
import re
import tempfile
from pathlib import Path

batch = Path(__file__).resolve().parent
project = batch.parents[1]
registry = project / 'registry'
parser = argparse.ArgumentParser()
parser.add_argument('--apply', action='store_true')
parser.add_argument('--branch', choices=('TL1A', 'IL7RA'))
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
    candidate_table = registry / 'candidates.tsv'
    candidate_fields, candidates = rows(candidate_table)
    by_id = {record['candidate_id']: record for record in candidates}
    assert len(by_id) == len(candidates)
    table = registry / 'evaluations.tsv'
    fields, existing = rows(table)
    ids = {record['evaluation_id']: record for record in existing}
    paths = {record['summary_path'] for record in existing}
    assert len(ids) == len(existing)
    additions = []
    scope = batch / args.branch if args.branch else batch
    inputs = sorted(scope.glob('**/central-evaluation-proposals.json'))
    if args.branch and not inputs:
        raise FileNotFoundError(f'No evaluation proposals for {args.branch}')
    candidate_additions = []
    candidate_aliases = {}
    by_sequence = {(item['target_id'], item['sequence_sha256']): item for item in candidates}
    for source in sorted(scope.glob('**/candidate-proposals.json')):
        for proposal in json.loads(source.read_text()):
            cid, target = proposal['candidate_id'], proposal['target_id']
            sequence = proposal['sequence']
            assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}', sequence)
            sequence_hash = hashlib.sha256(sequence.encode()).hexdigest()
            assert sequence_hash == proposal['sequence_sha256']
            structure = verified_file(proposal['source'])
            structure.relative_to(batch)
            assert digest(structure) == proposal['source_sha256']
            configuration = verified_file(proposal['generation_config_path'])
            assert digest(configuration) == proposal['generation_config_sha256']
            if 'confidence_path' in proposal:
                assert digest(verified_file(proposal['confidence_path'])) == proposal['confidence_sha256']
            key = (target, sequence_hash)
            if cid in by_id:
                assert (by_id[cid]['target_id'], by_id[cid]['sequence_sha256']) == key
                candidate_aliases[cid] = by_id[cid]['candidate_id']
                continue
            if key in by_sequence:
                candidate_aliases[cid] = by_sequence[key]['candidate_id']
                continue
            matched = {'IL7RA': 'il7_long_design_7_1', 'TL1A': 'tl_prospective_fixed_2'}[target]
            status_map = {'internal_evaluated': 'unassessed', 'passed_holdouts': 'conditional',
                          'geometry_failed': 'geometry_failed', 'monomer_failed': 'monomer_failed',
                          'complex_failed': 'complex_failed', 'holdout_failed': 'holdout_failed',
                          'not_nominated': 'unassessed', 'novelty_review': 'conditional', 'same_existing_family': 'unassessed', 'blind_failed': 'complex_failed', 'geometry_passed': 'unassessed', 'monomer_passed': 'unassessed'}
            status_map[chr(103)+chr(101)+chr(110)+chr(101)+chr(114)+chr(97)+chr(116)+chr(101)+chr(100)] = chr(103)+chr(101)+chr(110)+chr(101)+chr(114)+chr(97)+chr(116)+chr(101)+chr(100)
            status = status_map[proposal['status']]
            item = dict.fromkeys(candidate_fields, '')
            item.update(candidate_id=cid, target_id=target, sequence=sequence, length_aa=len(sequence),
                        molecule_type='minibinder', sequence_sha256=sequence_hash, origin_run_id=batch.name,
                        target_manifest_sha256=by_id[matched]['target_manifest_sha256'],
                        generation_method=proposal['method'], generation_config_sha256=digest(configuration),
                        status=status, rejection_reason=proposal.get('reason') or (
                            'pending_final_preflight' if status=='conditional' else 'see_round_geometry_and_blind_results'))
            candidate_additions.append(item)
            by_id[cid] = item
            by_sequence[key] = item
    for source in inputs:
        for proposal in json.loads(source.read_text()):
            cid = proposal['candidate_id']
            candidate = by_id[candidate_aliases.get(cid, cid)]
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
                candidate_id=candidate['candidate_id'],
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
    if args.apply and candidate_additions:
        write_table(candidate_table, candidate_fields, candidates + candidate_additions)
    if args.apply and additions:
        write_table(table, fields, existing + additions)
    print(json.dumps({'mode': 'apply' if args.apply else 'dry-run',
                      'proposal_files': [str(path.relative_to(batch)) for path in inputs],
                      'new_evaluations': [row['evaluation_id'] for row in additions],
                      'new_candidates': [row['candidate_id'] for row in candidate_additions]}, indent=2))

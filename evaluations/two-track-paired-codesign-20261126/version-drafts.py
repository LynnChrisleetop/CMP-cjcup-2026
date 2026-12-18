import csv
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import sys
from pathlib import Path

batch = Path(__file__).resolve().parent
project = batch.parents[1]
report = json.loads((batch / 'draft-evidence.json').read_text())
for track, count in [('TL1A', 6), ('IL7RA', 4)]:
    if sys.argv[1:] and track not in sys.argv[1:]:
        continue
    source = project / 'submissions' / track / '20261126_v12'
    checks = ['sha256sum', '--check', '--quiet', 'SHA256SUMS']
    subprocess.run(checks, cwd=source, check=True)
    destination = source.with_name('20261126_v13')
    evidence = batch / 'evidence' / f'v12-{track}-novelty.json'
    novelty = {row['candidate']: row for row in json.loads(evidence.read_text())['candidates']}
    with (source / 'sequences.csv').open(newline='') as stream:
        candidates = list(csv.DictReader(stream))
    assert len(candidates) == count == len({row['name'] for row in candidates})
    assert count == len({row['sequence'] for row in candidates})
    for row in candidates:
        assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{40,100}', row['sequence'])
        item = novelty[row['name']]
        assert item['decision'] == 'no_conflict_with_available_local_refs'
        assert item['sequence_sha256'] == hashlib.sha256(row['sequence'].encode()).hexdigest()
    section = report['draft_evidence'][track]
    if not destination.exists():
        with tempfile.TemporaryDirectory(prefix='.draft-v13-', dir=source.parent) as parent:
            stage = Path(parent) / destination.name
            shutil.copytree(source, stage)
            shutil.copyfile(evidence, stage / 'ROUND_BASELINE_NOVELTY.json')
            (stage / 'ROUND_DIAGNOSTICS.json').write_text(json.dumps(section, ensure_ascii=False, indent=2) + '\n')
            if track == 'TL1A':
                (stage / 'TAIL72_GEOMETRY_RISK.json').write_text(json.dumps(section, ensure_ascii=False, indent=2) + '\n')
            novelty_table = stage / 'NOVELTY_PREFLIGHT.tsv'
            with novelty_table.open(newline='') as stream:
                reader = csv.DictReader(stream, delimiter='\t')
                fields, lines = reader.fieldnames, list(reader)
            for row in lines:
                if 'draft' in row:
                    row['draft'] = destination.name
            with novelty_table.open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fields, delimiter='\t')
                writer.writeheader()
                writer.writerows(lines)
            method = stage / 'design_summary.md'
            text = method.read_text()
            data = json.loads((stage / 'FINAL_PREFLIGHT.json').read_text())
            data.update(previous_version=source.name, rows=count, added=[], summary_chars=len(text),
                        uploaded=False, submitted=False, official_novelty='unverified',
                        round_diagnostics=str((batch / 'draft-evidence.json').relative_to(project)))
            (stage / 'ROUND_NOMINATIONS.json').write_text('[]\n')
            (stage / 'FINAL_PREFLIGHT.json').write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n')
            (stage / 'README.md').write_text(f'本地草稿 {destination.name}，共 {count} 条。ROUND_DIAGNOSTICS 记录本轮复核证据。\n')
            (stage / 'SHA256SUMS').write_text(''.join(
                hashlib.sha256(file.read_bytes()).hexdigest() + '  ' + file.name + '\n'
                for file in sorted(stage.iterdir()) if file.is_file() and file.name != 'SHA256SUMS'))
            subprocess.run(checks, cwd=stage, check=True)
            stage.rename(destination)
    subprocess.run(checks, cwd=destination, check=True)
    assert (source / 'sequences.csv').read_bytes() == (destination / 'sequences.csv').read_bytes()
    assert json.loads((destination / 'ROUND_DIAGNOSTICS.json').read_text()) == section
    print(track, destination, count)

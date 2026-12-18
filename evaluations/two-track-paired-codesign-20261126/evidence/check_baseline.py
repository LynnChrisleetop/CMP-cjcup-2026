import csv,hashlib,json
from pathlib import Path
def read(p,delimiter='\t'):
 with p.open(newline='') as f: return list(csv.DictReader(f,delimiter=delimiter))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
here=Path(__file__).resolve().parent
c=read(Path('registry/candidates.tsv')); e=read(Path('registry/evaluations.tsv'))
byid={r['candidate_id']:r for r in c}
assert len(byid)==len(c) and len({r['evaluation_id'] for r in e})==len(e)
mismatches=[r['evaluation_id'] for r in e if r['candidate_id'] not in byid or r['sequence_sha256']!=byid[r['candidate_id']]['sequence_sha256'] or r['target_id']!=byid[r['candidate_id']]['target_id']]
bad=[r['candidate_id'] for r in c if hashlib.sha256(r['sequence'].encode()).hexdigest()!=r['sequence_sha256'] or len(r['sequence'])!=int(r['length_aa'])]
draft={}
files=[Path('registry/candidates.tsv'),Path('registry/evaluations.tsv')]
files+=list(Path('evaluations/two-track-paired-codesign-plan-20261126').glob('*.md'))
files+=list(here.parent.glob('*/preregister.json'))+list(here.parent.glob('*/pair-config.json'))
for t in ('TL1A','IL7RA'):
 d=Path('submissions')/t/'20261126_v12'
 rows=read(d/'sequences.csv',',')
 files.extend((d/'SHA256SUMS',d/'sequences.csv'))
 draft[t]={'rows':len(rows),'registry_mismatch':[r['name'] for r in rows if r['name'] not in byid or r['sequence']!=byid[r['name']]['sequence'] or byid[r['name']]['target_id']!=t]}
out=dict(candidates=len(c),evaluations=len(e),evaluation_candidate_conflicts=mismatches,sequence_hash_or_length_errors=bad,draft=draft,snapshot_sha256={str(x.relative_to(Path.cwd()) if x.is_absolute() else x):sha(x) for x in sorted(files)})
(here/'baseline-integrity.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))

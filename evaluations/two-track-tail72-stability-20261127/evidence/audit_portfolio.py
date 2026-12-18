import csv,hashlib,json
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent
def load(path, sep='\t'):
 with Path(path).open(newline='') as f:return list(csv.DictReader(f,delimiter=sep))
registry=load('registry/candidates.tsv')
reg={r['candidate_id']:r for r in registry}
assert len(reg)==len(registry)
report={}
records=[]
for tr in ('TL1A','IL7RA'):
 d=Path('submissions')/tr/'20261126_v13'
 source=json.loads((p/f'v13-{tr}-novelty.json').read_text())
 input_hash=hashlib.sha256((d/'sequences.csv').read_bytes()).hexdigest()
 assert input_hash==source['draft_sha256']
 results={r['candidate']:r for r in source['candidates']}
 meta=json.loads((d/'FINAL_PREFLIGHT.json').read_text())
 roles={r['name']:r['role'] for r in load(d/'candidate_mapping.tsv')}
 rows=load(d/'sequences.csv',',')
 assert len(rows)<=20 and len({r['name'] for r in rows})==len({r['sequence'] for r in rows})==len(rows)==meta['rows']
 assert not meta['submitted'] and not meta['uploaded']
 ct=Counter()
 for row in rows:
  n,s=row['name'],row['sequence']
  h=hashlib.sha256(s.encode()).hexdigest()
  ev=results[n]
  c=reg[n]
  assert h==ev['sequence_sha256']==c['sequence_sha256'] and s==c['sequence'] and c['target_id']==tr
  passing=ev['decision']=='no_conflict_with_available_local_refs'
  state='conditional' if n in meta.get('conditional_draft_rows',[]) or c['status']=='conditional' else ('qualified_local_draft' if passing and c['status']=='shortlisted' else 'pending_local_review')
  limit='Official eligibility not evaluated; inherited local shortlist reviewed.'
  if n=='tl_fixed2_next_a53n': limit='Schedule-sensitive backup; retain separate protocol ranking.'
  if n=='tl_dualmotif69_2_variant1_tail72': limit='Independent backup; prior overlaps did not recur in eight new structures; did not meet 5/6 replacement gate.'
  if n=='tl_dualmotif69_2_variant1_tail72':
   state='conditional'
   limit='Focal Lys54–Tyr117 overlap recurred in newer paired controls; geometry pending this round. See calibration-expansion round summary.'
  ct[state]+=1
  records.append(dict(track=tr,candidate=n,sequence_sha256=h,status=state,role=roles[n],local_format_pass=True,local_reference_decision=ev['decision'],official_status='unverified',qualification_limit=limit))
 report[tr]=dict(rows=len(rows),local_status=dict(ct),unfilled_draft_slots=20-len(rows),official_status='unverified')
with (p/'v13-portfolio-rows.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,list(records[0]),delimiter='\t');w.writeheader();w.writerows(records)
(p/'v13-portfolio-audit.json').write_text(json.dumps(dict(tracks=report,uploaded=False,submitted=False),indent=2)+'\n')
print(report)

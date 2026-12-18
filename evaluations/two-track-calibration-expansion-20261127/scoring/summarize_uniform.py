import json
from collections import Counter,defaultdict
from pathlib import Path
from statistics import median
p=Path(__file__).parent
x=json.loads((p/'uniform-results.json').read_text()); rows=x['rows']
g=defaultdict(list)
for r in rows:
 if r['is_draft']:g[(r['track'],r['candidate'],r['profile'])].append(r)
fields=['best_pair_min','worst_pair_min','merged_min','best_pair_max','merged_max']
lines=['track\tcandidate\tprofile\tn\t'+'\t'.join(f'med_{s}_{k}' for s in ('0','8','15') for k in fields)]
for (t,c,m),rs in sorted(g.items()):
 vals=[median(r['scores'][s][k] for r in rs) for s in ('0','8','15') for k in fields]
 lines.append('\t'.join([t,c,m,str(len(rs)),*(f'{n:.5f}' for n in vals)]))
(p/'draft-score-summary.tsv').write_text('\n'.join(lines)+'\n')
tr={}
for t in x['draft']:
 rr=[r for r in rows if r['track']==t];d=[r for r in rr if r['is_draft']]
 def counts(a):
  z=[r['scores'] for r in a]
  return dict(n=len(a),direction_max_gap_at_least_0_02=sum(x['0']['best_pair_max']-x['0']['best_pair_min']>=.02 for x in z),
    grouped_gap_at_least_0_02=sum(abs(x['0']['best_pair_min']-x['0']['merged_min'])>=.02 for x in z),
    weakest_gap_at_least_0_02=sum(abs(x['0']['best_pair_min']-x['0']['worst_pair_min'])>=.02 for x in z),
    mask_8A_gap_at_least_0_02=sum(abs(x['0']['best_pair_min']-x['8']['best_pair_min'])>=.02 for x in z),
    mask_15A_gap_at_least_0_02=sum(abs(x['0']['best_pair_min']-x['15']['best_pair_min'])>=.02 for x in z))
 tr[t]=dict(all_rows=counts(rr),draft_rows=counts(d),draft_missing_raw=sorted(set(x['draft'][t])-{r['candidate'] for r in d}))
report=dict(tracks=tr,skipped=dict(Counter(r['reason'] for r in x['skipped'])),notes=['Pair minimum remains ranking proxy; max, worst pair, merged and distance-filtered variants are sensitivity diagnostics.', 'No official chain aggregation or threshold assumed.', 'Medians use all archived rows within profile and candidate; these are not matched paired comparisons.'])
(p/'score-sensitivity.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report))

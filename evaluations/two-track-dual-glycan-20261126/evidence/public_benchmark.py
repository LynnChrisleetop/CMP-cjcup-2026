import csv, json, math
from collections import Counter, defaultdict
from pathlib import Path
here=Path(__file__).resolve().parent
rows=[x['row'] for x in json.loads((here/'anthropic-il7ra-design-summary.json').read_text())['rows']]
methods={'ESMFold2':['ipsae_min_ef2full'],
         'ESMFold2_plus_pose':['ipsae_min_ef2full','sc_dockq_ef2full'],
         'ESMFold2_pose_plus_OF3':['ipsae_min_ef2full','sc_dockq_ef2full','ipsae_min_of3']}
fields=set(sum(methods.values(),[]))
groups=defaultdict(list)
missing=0
for x in rows:
    if any(not isinstance(x.get(k),(float,int)) or not math.isfinite(x[k]) for k in fields):
        missing+=1
    else:
        groups[(x['design_model'],x['campaign'])].append(x)

def scores(rows,field):
    ordered=sorted(x[field] for x in rows)
    return {x['uuid']:(sum(v< x[field] for v in ordered)+.5*sum(v==x[field] for v in ordered))/len(ordered) for x in rows}

results=[]
for group, batch in sorted(groups.items()):
    k=min(10,len(batch))
    ranks={field:scores(batch,field) for field in fields}
    for method, selected in methods.items():
        ranking=sorted(batch,key=lambda x:(-sum(ranks[field][x['uuid']] for field in selected),x['uuid']))[:k]
        results.append(dict(group=list(group),method=method,n=len(batch),positive=sum(x['binder_final'] is True for x in batch),k=k,
                            hits=sum(x['binder_final'] is True for x in ranking),
                            both_vendor_hits=sum(x['vendor_agreement']=='both_bind' for x in ranking)))

pooled={m:{'hits':sum(r['hits'] for r in results if r['method']==m),'k':sum(r['k'] for r in results if r['method']==m)} for m in methods}
report=dict(input_rows=len(rows),complete_case_excluded=missing,results=results,pooled=pooled,
            label_agreement=dict(Counter(x['vendor_agreement'] for x in rows)),
            limitations=['Equal-weight rank fusion is fixed, with no training. Scores are ranked within model/campaign.',
                         'No verified backbone-family IDs; campaign strata are not backbone-disjoint holdouts. This is descriptive.',
                         'These are already selected experimental examples with multi-seed score summaries. Values do not calibrate official single-seed scoring.'])
with (here/'public-IL7RA-benchmark.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print(pooled)

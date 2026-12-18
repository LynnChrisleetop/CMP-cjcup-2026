from pathlib import Path
import json,re

work=Path(__file__).resolve().parent
events={}
current=None
for line in (work/'generator.log').read_text().splitlines():
    label=re.match(r'Stage (\d+):',line)
    if label:
        current=int(label.group(1))
    row=re.match(r'^(\d+) models (\[[^\]]*\]) recycles (\d+) hard (\d+) soft ([\d.]+) temp ([\d.]+)',line)
    if not row or current is None:continue
    n,models,recycles,hard,soft,temp=row.groups()
    obs=dict(step=int(n),models=json.loads(models),recycles=int(recycles),hard=bool(int(hard)),
             soft=float(soft),temperature=float(temp))
    for key in ('loss','pae','i_pae','i_con','plddt','i_ptm'):
        value=re.search(r'(?<!\S)'+key+r' ([-\d.]+)',line)
        if value:obs[key]=float(value.group(1))
    events.setdefault(current,[]).append(obs)
out={}
for stage,items in events.items():
    out[stage]=dict(count=len(items),steps=[q['step'] for q in items], models=sorted({tuple(q['models']) for q in items}),
                    recycles=sorted({q['recycles'] for q in items}),first=items[0],last=items[-1],
                    trajectory_plddt_range=[min(q['plddt'] for q in items),max(q['plddt'] for q in items)])
(work/'actual-stage-audit.json').write_text(json.dumps(out,indent=2)+'\n')
print({stage:(metric['count'],metric['models'],metric['last']['plddt']) for stage,metric in out.items()})

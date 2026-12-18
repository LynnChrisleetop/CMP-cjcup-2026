from pathlib import Path
import json,time
v=Path(__file__).resolve().parent
q=v.with_name('tl1a-motif-scaffold-single-anchor-20261122')
arms=[v/'wide_anchor',v/'core_anchor',q/'single_anchor']
def load(f):
    try:
        return json.loads(f.read_text())
    except (FileNotFoundError,json.JSONDecodeError):
        return {}
for _ in range(360):
    rows=[]
    for arm in arms:
        state=load(arm/'screen-status.json')
        generation=load(arm/'status.json')
        scores={}
        for seed in (46,47):
            scores[seed]={path.parent.name: load(path).get('ipSAE',{}).get('10') for path in sorted((arm/'ESM'/f'seed{seed}').glob('*/result.json'))}
        rows.append(dict(arm=arm.name,state=state.get('stage',generation.get('stage','queued')),scores=scores,error=state.get('error',generation.get('error'))))
    tmp=v/'panel-progress.tmp'
    tmp.write_text(json.dumps(rows,indent=2))
    tmp.replace(v/'panel-progress.json')
    if all(row['state'] in ('complete','failed') for row in rows):
        break
    time.sleep(30)

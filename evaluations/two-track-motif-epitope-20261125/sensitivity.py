import json
from pathlib import Path
import common as c

work=c.root/'sensitivity'
source=c.root/'TL1A/A'
decision_path=source/'decisions.json'
d=c.read(decision_path)
qualified=c.read(source/'properties/summary.json') if (source/'properties/summary.json').is_file() else []
selected=[x for x in qualified if x['eligible_to_screen_novelty']]
if not selected:
    c.dump(work/'status.json',dict(stage='complete',required=False,
         reason='no TL1A A candidate passing both holdouts and properties'))
    raise SystemExit(0)
assert len(selected)==1
cid=selected[0]['id']
parent='tl_prospective_fixed_2'
seed=c.plan['holdout_seeds'][-1]
seqs=c.read(source/'inference/inputs/sequences.json')
chosen={name:seqs[name] for name in [parent,cid]}
c.publish_inputs('TL1A',work,chosen)
result=c.run(seed,[parent,cid],'TL1A',work,profile='paper_schedule')
a,apo=result[cid]
p,pp=result[parent]
x=next(x for x in d['observations'] if x['seed']==seed and x['candidate']==cid)
record=dict(stage='complete',required=True,seed=seed,profile='paper_schedule',candidate=cid,
            paper_candidate=a,paper_control=p,paper_candidate_vs_parent=c.score_deltas(a,p),
            historic_candidate_vs_parent=x['delta'],
            protein_pose=c.design_pose(apo,pp,'TL1A'),official_profile_verified=False)
c.dump(work/'status.json',record)
c.dump(work/'model-records.json',[p,a])
print(json.dumps(dict(candidate=cid,seed=seed,paper=record['paper_candidate_vs_parent'],
   history=x['delta'],hard_overlaps=a['hard_overlaps'])))

import json,subprocess,sys
from pathlib import Path
r=Path(__file__).resolve().parent
subprocess.run([sys.executable,str(r/'score.py')],check=True)
rows=json.loads((r/'metrics.json').read_text())
assert {x['mode'] for x in rows}=={'N','M','C','NM','NC','MC'}
assert all(x['seed']==47 for x in rows)
regions={'N':[[21,93]],'M':[[94,166]],'C':[[167,239]],'NM':[[21,166]],'NC':[[21,93],[167,239]],'MC':[[94,239]],'full':[[21,239]]}
passing=[x for x in rows if x['passes']]
winner=max(passing,key=lambda x:(x['ipSAE10'],x['consensus_pairs_matched'])) if passing else dict(mode='full')
winner['regions']=regions[winner['mode']]
p=r/'frozen-selection.json'
with p.open('x') as f:json.dump(winner,f,indent=2)
subprocess.run(['python3',str(r/'launch.py'),json.dumps([[['blind',50,winner['regions']]],[['blind',51,winner['regions']]]])],check=True)

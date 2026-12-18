import json, time
from pathlib import Path
r=Path(__file__).resolve().parent
expected=set(json.loads((r/'inputs/sequences.json').read_text()))
for _ in range(480):
    rows=[json.loads(p.read_text()) for p in sorted((r/'predictions').glob('*/result.json'))]
    if {x['id'] for x in rows} == expected:
        assert len(rows)==4
        assert len({(x['seed'],x['loops'],x['sampling_steps'],x['msa_sha256']) for x in rows})==1
        rows.sort(key=lambda x:(-x['ipSAE']['10'],x['id']))
        tmp=r/'summary.tmp'
        tmp.write_text(json.dumps(rows,indent=2))
        tmp.replace(r/'summary.json')
        print([(x['id'],x['ipSAE']) for x in rows],flush=True)
        break
    time.sleep(15)

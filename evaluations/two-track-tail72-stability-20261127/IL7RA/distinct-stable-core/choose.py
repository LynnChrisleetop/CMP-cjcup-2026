import json,sys
from pathlib import Path
rows=json.load(open('inverse-proposals.json'))
if sys.argv[1]=='initial':
    Path('novelty-input.fasta').write_text(''.join(f">{x['id']}"+chr(10)+x['sequence']+chr(10) for x in rows))
    selected=[]
else:
    novelty={x['candidate']:x['decision'] for x in json.load(open('novelty.json'))['candidates']}
    selected=[x for x in rows if novelty.get(x['id'])=='no_conflict_with_available_local_refs']
Path('panel.json').write_text(json.dumps(selected,indent=2)+chr(10))

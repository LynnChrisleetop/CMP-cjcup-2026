from pathlib import Path
import json

work=Path(__file__).resolve().parent
project=work.parents[3]
configured=json.loads((work/'selected.json').read_text())
rows=[dict(row,source=str((project/row['source']).resolve()),parent='tl_prospective_fixed_2') for row in configured]
destination=work/'inference-panel.json'
destination.write_text(json.dumps(rows,indent=2)+'\n')
print('independent evaluation nominees:',len(rows))

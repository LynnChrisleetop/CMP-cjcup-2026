from portfolio_geometry import r,read,save,audit
from pathlib import Path
plan=read(r/'generation-inputs.json')
rows=read(r/'inverse-proposals.json')
notes=[]
for row in rows:
 if row['duplicate_or_parent']:
  notes.append(row)
  continue
 metrics=audit(row['source'],'D',plan['groups_uniprot'],plan['alignment_core_uniprot'])
 notes.append(dict(row,**metrics))
save(r/'pre-screen.json',notes)
with (r/'novelty-input.fasta').open('w') as f:
 for x in notes:
  if x.get('geometry_pass'):f.write('>'+x['id']+'\n'+x['sequence']+'\n')
for x in notes:
 print(x['id'],x.get('geometry_pass'),x.get('multi_conformer_support'))

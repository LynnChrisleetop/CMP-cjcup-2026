
from pathlib import Path
import sys,json
f=Path(sys.argv[1]);sys.argv[1]='px_independent'
ns={'__file__':str(f)}
exec(f.read_text().split("try:\n state('waiting_generation')",1)[0],ns)
u=ns['d']
ns['eligible']=ns['rd'](u/'fold-selected.json')
y=[]
for f in sorted((u/'ESM/seed46').glob('*/result.json')):
 s=ns['rd'](f)
 g=ns['eval_motif'](f.with_name('model.pdb'))
 x=ns['np'].load(f.with_name('confidence-native.npz'))
 pl=float(x['plddt'].reshape(-1)[540:].mean())
 y.append(dict(id=s['id'],ipSAE10=s['ipSAE']['10'],ipTM=s['global_ipTM'],complex_binder_pLDDT=pl,**g))
print(json.dumps(y,indent=2))
if len(y)==len(ns['eligible']):
 (u/'first-seed-diagnostics.json').write_text(json.dumps(y,indent=2))

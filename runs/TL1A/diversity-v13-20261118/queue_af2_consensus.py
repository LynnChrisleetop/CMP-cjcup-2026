from pathlib import Path
import json,time,subprocess,sys
r=Path(__file__).resolve().parent;af=r.parent/'af2-diversity-v13-20261118'
f=r/'monomer-validation/alt80_design_3_0/status.json'
while not f.exists() or json.loads(f.read_text())['stage']!='complete':
 if f.exists() and json.loads(f.read_text())['stage']=='failed':raise RuntimeError('Monomer failure; inspect before consensus validation')
 time.sleep(10)
items=json.loads((r/'alt3-interface-consensus/selection.json').read_text())
# Cap-retaining substitution first; then cap change and combination.
ids=['alt80_consensus_02','alt80_consensus_01','alt80_consensus_03']
assert set(ids)=={x['id'] for x in items}
subprocess.run([sys.executable,str(af/'worker.py'),'0',*ids],check=True)
(r/'af2-consensus-complete.json').write_text(json.dumps({'stage':'complete','ids':ids}))

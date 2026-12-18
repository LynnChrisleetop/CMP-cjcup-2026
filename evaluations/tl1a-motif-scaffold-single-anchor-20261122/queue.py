from pathlib import Path
import json,sys,subprocess,time
q=Path(__file__).resolve().parent
parent=q.with_name('tl1a-motif-scaffold-v2-20261122')
d=q/'single_anchor'
base=q.parents[4]
py=sys.argv[1]
for _ in range(360):
    state=json.loads((parent/'core_anchor/screen-status.json').read_text())['stage']
    if state in ('failed','complete'):
        break
    time.sleep(30)
else:
    raise TimeoutError('L4 1 occupied by the original panel')
for script, argv, log in [
    (d/'run_pilot.py', ['python3','-u'], 'generation.log'),
    (q/'screen.py', [py,'-u'], 'screen.log'),
    (q/'finalize.py', ['python3','-u'], 'finalize.log'),
]:
    with (d/log).open('w') as out:
        subprocess.run([*argv,str(script),*(['single_anchor'] if log=='screen.log' else [])],cwd=d,stdout=out,stderr=subprocess.STDOUT,check=True)

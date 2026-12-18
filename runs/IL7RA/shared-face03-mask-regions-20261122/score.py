import sys,json,subprocess
from pathlib import Path
r=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
for name in ('diagnose.py','evaluate_esm.py'):
    subprocess.run([sys.executable,str(r/name)],check=True,stdout=subprocess.DEVNULL)
d=read(r/'diagnostics.json')
e={(x['seed'],x['mode']):x for x in read(r/'ESMFold2-recheck.json')}
base=r.parent/'shared-face03-mask-swap-20261122/capture-47/shared_face_03'
pre=read(base/'rng-audit.json')['pre_diffusion']
rows=[]
for row in d['rows']:
    key=row['seed'],row['mode']
    rms=min(x['pose_RMSD_A'] for x in e[key]['cross_engine'])
    audit=read(r/f'{key[1]}-{key[0]}/shared_face_03/rng-audit.json')
    if key[0]==47:assert audit['pre_diffusion']==pre
    row['nearest_A']=rms
    row['passes']=rms<=5 and row['ipSAE10']>=.3 and row['consensus_pairs_matched']>=22
    rows.append({k:row[k] for k in ['seed','mode','ipSAE10','consensus_pairs_matched','contact_PAE_A','consensus_PAE_A','nearest_A','passes']})
(r/'metrics.json').write_text(json.dumps(rows,indent=2))
for row in rows:print(row)

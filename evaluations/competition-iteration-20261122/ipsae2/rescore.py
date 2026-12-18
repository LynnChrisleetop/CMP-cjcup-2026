from pathlib import Path
import json,subprocess,time,shutil
r=Path(__file__).resolve().parent
p=r.parents[2]
prev=p/'evaluations/competition-panel-20261122'
exe=r/'uv-env/bin/ipsae'
for _ in range(120):
 if exe.exists():break
 time.sleep(5)
else:raise TimeoutError('ipSAE2 installation')
settings=[]
for track,ids in [('TL1A',('alt80_design_3_0','d20_v12_02','d20_v12_07')),('IL7RA',('shared_face_03',))]:
 for seed in (46,47):
  for sid in ids:
   d=prev/track/f'seed{seed}'/sid
   dest=r/'rescore'/f'{track}-{sid}-{seed}';dest.mkdir(parents=True,exist_ok=True)
   for k in ('model.pdb','confidence.json'):
    shutil.copyfile(d/k,dest/k)
   cmd=[str(exe),'model.pdb','confidence.json','--output-file','ipsae2.tsv']
   if track=='TL1A':cmd+=['--group','A+B+C']
   subprocess.run(cmd,cwd=dest,check=True)
   settings.append(dict(track=track,id=sid,seed=seed,old_ipSAE10=json.loads((d/'result.json').read_text())['ipSAE']['10'],tsv=str((dest/'ipsae2.tsv').relative_to(r))))
(r/'rescore-index.json').write_text(json.dumps(settings,indent=2))

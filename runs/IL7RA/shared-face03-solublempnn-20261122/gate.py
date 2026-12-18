from pathlib import Path
import json,time,subprocess,sys
r=Path(__file__).resolve().parent;a=r/'af2-complex';f=r/'fold-screen'
def j(p):return json.loads(p.read_text())
def state(stage,**info):(r/'validation-status.json').write_text(json.dumps(dict(stage=stage,**info),indent=2))
state('waiting_for_fold')
for _ in range(120):
 try: status=[j(f/f'status-{g}.json')['stage'] for g in range(2)]
 except (FileNotFoundError,json.JSONDecodeError):status=[]
 if 'failed' in status:
  state('fold_failed');raise SystemExit(1)
 if status==['complete']*2:break
 time.sleep(5)
else:
 state('fold_wait_timeout');raise SystemExit(1)
panel=j(r/'fold-screen-selection.json')
raw=sum((j(f/f'results-{g}.json') for g in range(2)),[])
rows=[]
for x in panel:
 z=[q for q in raw if q['id']==x['id']]
 assert len(z)==2
 pl=min(q['pLDDT'] for q in z);rms=max(q['CA_RMSD_to_design_A'] for q in z)
 rows.append(dict(x,min_pLDDT=pl,max_RMSD_A=rms,passed=pl>=80 and rms<=2.5))
(r/'fold-summary.json').write_text(json.dumps(rows,indent=2))
c=sorted((x for x in rows if x['passed'] and x['id']!='shared_face_03'),key=lambda x:(-x['min_pLDDT'],x['max_RMSD_A']))
if not c:
 state('complete_no_variant_pass');raise SystemExit(0)
chosen=[next(x for x in rows if x['id']=='shared_face_03'),c[0]]
(a/'sequences.json').write_text(json.dumps({x['id']:x['sequence'] for x in chosen}))
state('complex_running',ids=[x['id'] for x in chosen])
jobs=[subprocess.Popen([sys.executable,str(a/'worker.py'),str(g),x['id']]) for g,x in enumerate(chosen)]
rc=[p.wait() for p in jobs]
state('complex_failed' if any(rc) else 'complex_complete',codes=rc,ids=[x['id'] for x in chosen])

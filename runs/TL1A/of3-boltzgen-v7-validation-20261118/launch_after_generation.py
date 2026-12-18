from pathlib import Path
import subprocess,json,time,datetime,traceback
v=Path(__file__).resolve().parent
r=v.parent/'boltzgen-v7-helical80-20261118'
old=v.parent/'of3-v6-crosscheck-20261118'
def status(stage,**kw):
 p=v/'status.tmp';p.write_text(json.dumps({'stage':stage,'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw},indent=2));p.replace(v/'status.json')
try:
 status('waiting_generation')
 while True:
  s=json.loads((r/'status.json').read_text())
  if s['stage']=='failed':raise RuntimeError('Generation failed; inspect pilot status before resuming')
  if s['stage']=='complete':break
  time.sleep(15)
 subprocess.run(['/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/boltzgen-v6-env/bin/python',str(r/'review_generated.py')],check=True)
 rows=json.loads((r/'generated-review.json').read_text());items=[];seen=set()
 for x in rows:
  if x['stage']!='intermediate_designs_inverse_folded':continue
  seq=x['binder_sequence']
  if seq in seen:continue
  if not (80<=len(seq)<=100 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY') and x['target_sequences_exact'] and x['min_interface_CA_A']>=3.2 and x['target_trimer_CA_RMSD_A']<1.0):continue
  seen.add(seq)
  name='bg7_'+Path(x['file']).stem
  item={'id':name,'sequence':seq,'source':x['file'],'generated_geometry':x,'qualification':'provisional input only; not a qualified binder'}
  items.append(item)
  body=json.loads((old/'original84.json').read_text());body['name']='TL1A_'+name;body['chains'][-1]['sequence']=seq
  (v/(name+'.json')).write_text(json.dumps(body,indent=2))
 (v/'selection.json').write_text(json.dumps(items,indent=2))
 if items:
  status('launching_crossvalidation',candidates=len(items))
  subprocess.run(['/pyg-vepfs/public/qlw/openfold3/.venv/bin/python',str(v/'run_of3.py')],cwd=v,check=True)
 else:status('complete',candidates=0,qualified_candidates=0,note='No generated sequences passed provisional geometry checks; no OF3 jobs submitted.')
except BaseException as e:
 status('failed',error=str(e),traceback=traceback.format_exc());raise

from pathlib import Path
import json,datetime
from of3_cli.complex import ComplexClient
r=Path(__file__).resolve().parent;runs=r.parent
data={'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'generation':{},'AF2':{},'OF3':{},'failures':[]}
for a in json.loads((r/'arms.json').read_text()):
 d=r/a['name'];s=json.loads((d/'status.json').read_text())
 data['generation'][a['name']]={'stage':s['stage'],'backbones':len(list((d/'outputs/intermediate_designs').glob('*.cif'))),'sequences':len(list((d/'outputs/intermediate_designs_inverse_folded').glob('*.cif')))}
 if s['stage']=='failed':data['failures'].append({'where':str(d),'error':s.get('error')})
for f in sorted((runs/'af2-diversity-v13-20261118').glob('*/status.json')):
 s=json.loads(f.read_text());data['AF2'][f.parent.name]={k:s[k] for k in ['stage','model','recycle','binder_plddt','models'] if k in s}
 if s['stage']=='failed':data['failures'].append({'where':str(f),'error':s.get('error')})
c=ComplexClient()
for d in sorted(runs.glob('of3-diversity-v13-*-20261118')):
 if not (d/'status.json').exists():continue
 s=json.loads((d/'status.json').read_text());rec={k:s[k] for k in ['stage','sequence_id','completed','job_id'] if k in s}
 if s['stage']=='running':
  try:
   j=c.status(s['job_id'])
   rec['server']={k:j.get(k) for k in ['status','progress','started_at','error_message']}
   (d/'latest-server-status.json').write_text(json.dumps(j,indent=2))
   if j['status']=='failed':data['failures'].append({'where':str(d),'error':j.get('error_message')})
  except Exception as e:rec['server_check_error']=str(e)
 if s['stage']=='failed':data['failures'].append({'where':str(d),'error':s.get('error')})
 data['OF3'][d.name]=rec
data['auxiliary']={}
for rel in ['self-association-of3/status.json','self-association-mpnn-of3/status.json','monomer-validation/alt80_design_3_0/status.json','monomer-validation/alt80_mpnn_3_0_t0_s1/status.json','alt3-interface-consensus/status.json','fourhelix-interface-rescue/status.json','soluble-mpnn-reserve/status.json']:
 f=r/rel
 if not f.exists():continue
 a=json.loads(f.read_text());data['auxiliary'][rel]={k:a[k] for k in ['stage','model','sequence_id','completed','selected','proposals'] if k in a}
 if a['stage']=='failed':data['failures'].append({'where':str(f),'error':a.get('error')})
(r/'live-status.json').write_text(json.dumps(data,indent=2))
print(json.dumps(data,indent=2))

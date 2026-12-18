from pathlib import Path
import subprocess,os,json,time,csv,hashlib,datetime
r=Path(__file__).resolve().parent
job='2122579404117782528'
env=os.environ.copy()
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy']:env.pop(k,None)
def call(args,filename,timeout=45):
 x=subprocess.run(['bohr','trisol']+args,env=env,capture_output=True,text=True,timeout=timeout)
 (r/filename).write_text(x.stdout);(r/(filename+'.stderr')).write_text(x.stderr)
 if x.returncode:raise RuntimeError('CLI failed '+str(args[:3])+': '+x.stderr[-500:])
 return x.stdout
def state(**d):
 d['updated_at']=datetime.datetime.now(datetime.timezone.utc).isoformat();(r/'watch-status.json').write_text(json.dumps(d,indent=2))
try:
 start=time.monotonic()
 while time.monotonic()-start<10800:
  try:
   d=json.loads(call(['train','get',job,'-o','json'],'platform-status.json'))
   state(stage='watching',job_status=d['status'],message=d.get('message',''))
   if d['status'] in ['succeeded','failed','canceled','billing_failed']:break
   if d['status']=='running':
    call(['train','logs',job,'--tail','30'],'platform-log-latest.txt')
  except Exception as e:state(stage='poll_error',error=str(e))
  time.sleep(30)
 else:raise RuntimeError('Watch deadline exceeded; inspect bounded job')
 state(stage='archiving',job_status=d['status'])
 call(['train','logs',job,'--history','--tail','5000'],'platform-terminal.log')
 call(['train','output','ls',job,'-o','json'],'platform-output-list.json')
 call(['train','checkpoint','rescan',job,'--checkpoint-prefix','checkpoint-','--checkpoint-marker','COMPLETE'],'archive-request.txt')
 for attempt in range(40):
  archive=json.loads(call(['train','checkpoint','list',job,'-o','json'],'checkpoints.json'))
  ready=[x for x in archive.get('items',[]) if x.get('name')=='checkpoint-0001' and x.get('status')=='ready']
  if ready:break
  time.sleep(20)
 else:raise RuntimeError('Artifact archive did not become ready')
 cp=ready[0]
 state(stage='downloading',checkpoint_id=cp['id'])
 call(['train','checkpoint','download',job,cp['id'],'--output',str(r/'artifacts')],'download.log',timeout=600)
 rows={}
 for f in (r/'artifacts').rglob('*stats.csv'):
  with f.open() as stream:rows[str(f.relative_to(r/'artifacts'))]=sum(1 for _ in csv.DictReader(stream))
 files=[f for f in (r/'artifacts').rglob('*') if f.is_file()]
 size=sum(f.stat().st_size for f in files)
 manifest=[]
 for f in files:
  h=hashlib.sha256(f.read_bytes()).hexdigest();manifest.append(h+'  '+str(f.relative_to(r/'artifacts')))
 (r/'artifacts-SHA256SUMS').write_text('\n'.join(manifest)+'\n')
 result={'job_status':d['status'],'files':len(files),'bytes':size,'expected_files':cp.get('file_count'),'expected_bytes':cp.get('total_size_bytes'),'count_size_verified':len(files)==cp.get('file_count') and size==cp.get('total_size_bytes'),'csv_data_rows':rows,'pdb_files':len(list((r/'artifacts').rglob('*.pdb'))),'fasta_files':len(list((r/'artifacts').rglob('*.fasta'))),'checkpoint_id':cp['id']}
 (r/'artifact-audit.json').write_text(json.dumps(result,indent=2))
 state(stage='complete',**result)
 print(json.dumps(result),flush=True)
except Exception as e:
 state(stage='failed',error=str(e));raise

# Compare retained first-stage structures with the same baseline seed/length pairs.
import math
baseline=r.parent/'a100-pilot-20261117T132915'/'artifacts'
def structural_metrics(f):
 atoms=[]
 for line in f.read_text().splitlines():
  if line.startswith('ATOM  ') and line[12:16].strip()=='CA' and line[16] in [' ','A']:
   atoms.append((line[21],int(line[22:26]),tuple(float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)]),float(line[60:66])))
 binder=[a for a in atoms if a[0]=='B'];target=[a for a in atoms if a[0]=='A']
 clashes=sum(math.dist(a[2],b[2])<2.5 for a in target for b in binder)
 return {'file':str(f),'binder_length':len(binder),'binder_mean_ca_plddt':sum(a[3] for a in binder)/len(binder) if binder else None,'interchain_ca_clashes_below_2_5A':clashes}
comparison=[]
for name in ['TL1A_l82_s513007','TL1A_l72_s987751']:
 oldfiles=list((baseline/'design/Trajectory/Clashing').glob(name+'.pdb'))
 newfiles=[f for f in (r/'artifacts/design/Trajectory').rglob(name+'.pdb') if 'Relaxed' not in f.parts]
 row={'trajectory':name,'baseline':structural_metrics(oldfiles[0]) if oldfiles else None,'recycle2':structural_metrics(newfiles[0]) if len(newfiles)==1 else None,'new_matching_files':len(newfiles)}
 comparison.append(row)
(r/'controlled-comparison.json').write_text(json.dumps({'scope':'Same seeds/lengths, recycle count 1 versus 2. Folding/confidence and clashes only, not experimental binding performance. Missing structure means comparison unavailable, not zero quality.','comparisons':comparison,'artifact_audit':result},indent=2))

import subprocess,pathlib,json,time,concurrent.futures,datetime
r=pathlib.Path(__file__).parent.parent;m=r/'migration'
ssh='ssh -i '+str(m/'transfer_key')+' -o IdentitiesOnly=yes -o BatchMode=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile='+str(m/'known_hosts')+' -o ConnectTimeout=15 -o ServerAliveInterval=30 -o ServerAliveCountMax=4'
paths=['/opt/poreva','/opt/BindCraft','/opt/bindcraft-env','/opt/poreva-cpu-cache','/root/.cache/changjiang-cup-2026']
def copy(src):
 name=src.strip('/').replace('/','_');log=m/('rsync-'+name+'.log');t=time.time()
 a=['rsync','-aHz','--numeric-ids','--relative','--partial','--info=progress2','--stats','-e',ssh,'root@yrdb1465843.bohrium.tech:'+src,str(r)+'/']
 with log.open('a') as f: result=subprocess.run(a,stdout=f,stderr=subprocess.STDOUT)
 status={'source':src,'exit_code':result.returncode,'elapsed_seconds':round(time.time()-t,2),'completed_at':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 (m/(name+'-status.json')).write_text(json.dumps(status,indent=2))
 return status
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool: results=list(pool.map(copy,paths))
(m/'transfer-results.json').write_text(json.dumps(results,indent=2))


from pathlib import Path
import json,time,os,hashlib,datetime,fcntl
r=Path(__file__).resolve().parent
def classify(status,log):
 events=[]
 job=status.get("job_status",status.get("status"))
 if job:events.append(("job_status",job,{"status":job,"message":status.get("message","")}))
 if "Stage 1: Test Logits" in log:events.append(("compute_started","yes",{}))
 errors=[x for x in log.splitlines() if any(k in x for k in ["Traceback (most recent call last)","RESOURCE_EXHAUSTED","OutOfMemoryError","CUDA_ERROR","differs from reviewed","SyntaxError","ValueError","TypeError","AttributeError"])]
 if errors:events.append(("runtime_error",hashlib.sha256("\n".join(errors).encode()).hexdigest(),{"lines":errors[-15:]}))
 if status.get("stage") in ["complete","failed","poll_error"]:events.append(("monitor_state",status["stage"],status))
 return events
def run():
 lock=(r/"event-monitor.lock").open("w")
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:raise SystemExit("Event monitor already running")
 seen={}
 if (r/"event-state.json").exists():seen=json.loads((r/"event-state.json").read_text())
 while True:
  try:
   status=json.loads((r/"watch-status.json").read_text())
   log=(r/"platform-log-latest.txt").read_text() if (r/"platform-log-latest.txt").exists() else ""
   events=classify(status,log)
   watcher_pid=int((r/"watch-pid.txt").read_text())
   if not Path("/proc/"+str(watcher_pid)).exists() and status.get("stage")!="complete":events.append(("recovery_worker_missing",str(watcher_pid),status))
   for kind,value,data in events:
    if seen.get(kind)!=value:
     event={"time":datetime.datetime.now(datetime.timezone.utc).isoformat(),"job_id":"2122735210737971200","kind":kind,"value":value,"data":data}
     with (r/"events.jsonl").open("a") as f:f.write(json.dumps(event,ensure_ascii=False)+"\n");f.flush();os.fsync(f.fileno())
     seen[kind]=value
   tmp=r/"event-state.tmp";tmp.write_text(json.dumps(seen));tmp.replace(r/"event-state.json")
   tmp=r/"event-heartbeat.tmp";tmp.write_text(json.dumps({"pid":os.getpid(),"updated_at":datetime.datetime.now(datetime.timezone.utc).isoformat()}));tmp.replace(r/"event-heartbeat.json")
  except Exception as e:
   with (r/"event-monitor-errors.log").open("a") as f:f.write(str(e)+"\n")
  time.sleep(15)
if __name__=="__main__":run()

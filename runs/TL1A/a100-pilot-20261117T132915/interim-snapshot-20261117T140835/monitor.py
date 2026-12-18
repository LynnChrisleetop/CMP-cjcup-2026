import subprocess,time,pathlib
p=pathlib.Path('/trisol/output/tl1a-pilot')
start=time.monotonic()
with (p/'gpu-usage.csv').open('a') as f:
 while time.monotonic()-start<7500:
  x=subprocess.run(['nvidia-smi','--query-gpu=timestamp,index,memory.used,utilization.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=15)
  f.write(x.stdout);f.flush()
  if (p/'exit_code.txt').exists():break
  time.sleep(15)

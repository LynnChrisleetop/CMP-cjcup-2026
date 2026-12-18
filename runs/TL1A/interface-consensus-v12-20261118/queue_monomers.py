from pathlib import Path
import json,time,subprocess,sys
runs=Path(__file__).resolve().parent.parent
af=runs/'af2-interface-consensus-v12-20261118'
deadline=time.monotonic()+3600
while time.monotonic()<deadline:
 s=af/'d20_v12_02/status.json'
 if s.exists():
  stage=json.loads(s.read_text())['stage']
  if stage=='failed':raise RuntimeError('Preceding GPU1 job failed; inspect before scheduling.')
  if stage=='complete':break
 time.sleep(10)
else:raise TimeoutError('GPU1 predecessor did not finish')
subprocess.run([sys.executable,str(Path(__file__).resolve().parent/'monomer-validation/worker.py'),'1','d20_v12_02','d20_v12_07'],check=True)

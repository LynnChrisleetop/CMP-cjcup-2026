import pathlib,json,time,subprocess
m=pathlib.Path(__file__).parent
while not (m/'transfer-results.json').exists():time.sleep(10)
a=json.loads((m/'transfer-results.json').read_text())
if any(x['exit_code'] for x in a):
 (m/'verification-not-started.json').write_text(json.dumps({'reason':'transfer failure','results':a},indent=2))
else:
 with (m/'verification.log').open('w') as f:
  p=subprocess.run(['python3',str(m/'verify.py')],stdout=f,stderr=subprocess.STDOUT)
 (m/'verification-process.json').write_text(json.dumps({'exit_code':p.returncode}))


from pathlib import Path
import subprocess,concurrent.futures,json
r=Path(__file__).resolve().parent
def f(x):
 if 'pdf' not in x:return x['id'],'missing'
 name=x['id'];p=r/(name+'.pdf')
 try:
  subprocess.run(['curl','-fsSL','--max-time','120',x['pdf'],'-o',str(p)],check=True)
  subprocess.run(['pdftotext','-layout',str(p),str(p.with_suffix('.txt'))],check=True)
  return name,p.stat().st_size
 except Exception as e:return name,str(e)
with concurrent.futures.ThreadPoolExecutor() as w:
 for a in w.map(f,json.loads((r/'index.json').read_text())):print(a,flush=True)


from pathlib import Path
import concurrent.futures,urllib.request,re,json
r=Path(__file__).resolve().parent
ids=['US20220119493A1','US11667719B2','US20230340133A1','US11098128B2','WO2011104687A1','US20240417478A1']
def fetch(pid):
 u=f'https://patents.google.com/patent/{pid}/en'
 try:
  f=r/(pid+'.html')
  f.write_bytes(urllib.request.urlopen(u,timeout=28).read())
  s=f.read_text()
  hrefs=re.findall(r'https://patentimages.storage.googleapis.com/[^"<> ]+',s)
  pdf=next(x for x in hrefs if x.lower().endswith('.pdf'))
  return dict(id=pid,url=u,pdf=pdf,sequence_assets=sorted(set(x for x in hrefs if re.search(r'\.(xml|txt|zip)$',x,re.I))))
 except Exception as e:return dict(id=pid,url=u,error=str(e))
with concurrent.futures.ThreadPoolExecutor() as w:a=list(w.map(fetch,ids))
(r/'index.json').write_text(json.dumps(a,indent=2))

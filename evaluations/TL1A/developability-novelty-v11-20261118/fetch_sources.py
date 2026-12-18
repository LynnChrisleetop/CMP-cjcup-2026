from pathlib import Path
import urllib.request,json,hashlib,datetime,re,traceback
r=Path(__file__).resolve().parent;out=r/'sources';out.mkdir(exist_ok=True)
records=[]
def fetch(url,name,timeout=30):
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 research-audit'})
  with urllib.request.urlopen(req,timeout=timeout) as f:
   data=f.read();headers=dict(f.headers)
  (out/name).write_bytes(data)
  rec={'url':url,'file':name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'headers':{k:v for k,v in headers.items() if k.lower() in ['last-modified','etag','content-type','date']},'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 except Exception as e:rec={'url':url,'file':name,'error':str(e)}
 records.append(rec);(out/'retrieval-log.json').write_text(json.dumps(records,indent=2));print(rec,flush=True)
 return data if 'error' not in rec else None
html=fetch('https://aiprotein.sjtu.edu.cn/rules','rules.html',20)
if html:
 for link in re.findall(r'(?:src|href)=["\']([^"\']+\.js)["\']',html.decode(errors='replace')):
  url=urllib.parse.urljoin('https://aiprotein.sjtu.edu.cn/rules',link);fetch(url,Path(link).name,30)
fetch('https://api.github.com/repos/DunbrackLab/IPSAE/commits/main','ipsae-commit.json',25)
meta=out/'ipsae-commit.json'
if meta.exists():
 sha=json.loads(meta.read_text())['sha'];fetch('https://raw.githubusercontent.com/DunbrackLab/IPSAE/'+sha+'/ipsae.py','ipsae.py',25)
 fetch('https://raw.githubusercontent.com/DunbrackLab/IPSAE/'+sha+'/README.md','ipsae-README.md',25)
fetch('https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt','uniprot-reldate.txt',25)
